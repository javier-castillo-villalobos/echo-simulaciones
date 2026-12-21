"""Comprobación del modelo térmico con un programa de terceros: CalculiX (libre, GPL, www.calculix.de).

Monto la caja en 3D con elementos finitos y la resuelvo en régimen permanente con ccx 2.21:
- Caja de aluminio: paredes de 1 mm, pared de atrás de 4 mm y placa base de 2 mm, interior 250 × 250 × 150 mm.
- XPS de 25 mm por fuera del aluminio en 5 caras y de 15 mm en la de atrás (diseño final).
- Placas como bloques que dan su potencia: SDR (110 × 70) y potencia (85 × 80) sobre la base,
  CM5 (55 × 40) en la pared de atrás. Cada una sobre un pad de 2 mm con la k que da la conductancia
  que uso en echo_termico.py (SDR 7,5 W/K, CM5 5 W/K, potencia 2 W/K).
- Radiación entre todas las superficies de dentro (radiación de cavidad, CalculiX calcula los factores de vista).
- Por fuera: convección (h de la correlación del modelo) y radiación al entorno con ε = 0,9.
- Anclajes (4) y cables (1): columnas de 10 × 10 mm que atraviesan el XPS; en su cara de fuera pongo
  un coeficiente h tal que h·A = la conductancia de cada camino.
Comparo con echo_termico.py en los mismos casos: peor caso frío y TVAC +30 °C / 10 mbar al 120 %.
Uso: python caja_ccx.py                     -> diseño final, los dos casos, malla de 20 mm
     python caja_ccx.py --xps 20 --pared-atras 6   -> otra geometría
     opciones: --xps N, --xps-atras N, --pared-atras N, --paso N (mm), --solo frio|tvac_caliente, --solo-inp
     (hace falta ccx: en el PATH o con la variable CCX apuntando al ejecutable)
La pared de atrás más gruesa se modela subiendo su k en proporción al espesor (lo que importa es
cómo reparte el calor del CM5 a lo largo de la pared, y eso va con k·t).
"""
import json
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "termico"))
from echo_termico import Diseno, Modelo, FRIO, para_frio, para_calor, h_conv, NOMINAL  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
mm = 1e-3
# Opciones: --pared-atras N  -> pared de atrás (donde va el CM5) de N mm en vez de 1 mm
#           --paso N         -> tamaño máximo de celda en mm (10 por defecto; 20 para ir rápido)
def _opcion(nombre, defecto):
    return float(sys.argv[sys.argv.index(nombre) + 1]) if nombre in sys.argv else defecto
T_ATRAS = _opcion("--pared-atras", 4.0) * 1e-3     # pared de atrás de 4 mm
CCX = os.environ.get("CCX", "ccx")      # en Windows: set CCX=C:\ruta\a\ccx.exe (viene dentro de PrePoMax)
SOLO_INP = "--solo-inp" in sys.argv      # escribe el .inp y no lo resuelve (para abrirlo y resolverlo en PrePoMax)
PASO = _opcion("--paso", 20.0) * 1e-3              # 20 mm rápido (~4 min), 10 mm fino (~25 min)
TX_OPC = _opcion("--xps", 25.0) * 1e-3              # XPS de 25 mm
TXB = _opcion("--xps-atras", 15.0 if "--xps" not in sys.argv else TX_OPC * 1e3) * 1e-3   # final: 15 mm     # XPS de la cara de atrás (la del CM5)
SUFIJO = "_xps%d-%d_pared%d_malla%d" % (round(TX_OPC * 1e3), round(TXB * 1e3), round(T_ATRAS * 1e3), round(PASO * 1e3))


def lineas(*grupos, paso=None):
    """Junta todas las coordenadas que tienen que ser líneas de la malla y rellena huecos de más de 'paso'."""
    paso = paso or PASO
    xs = sorted(set(round(v, 6) for g in grupos for v in g))
    out = [xs[0]]
    for a, b in zip(xs[:-1], xs[1:]):
        n = max(1, int(np.ceil((b - a) / paso - 1e-9)))
        out += [a + (b - a) * k / n for k in range(1, n + 1)]
    return np.array(out)


def capas(a, b, n):
    return [a + (b - a) * k / n for k in range(n + 1)]


# ===== MEDIDAS: CAMBIA AQUÍ LA GEOMETRÍA (en metros; mm = 1e-3) =====
# Interior de la caja de 0 a 0,25 (x, y) y de 0 a 0,15 (z). x: izquierda→derecha, y: delante→atrás, z: abajo→arriba
L, Hc = 0.25, 0.15
TA, TB = 1 * mm, 2 * mm          # pared y base de aluminio
TX = TX_OPC                      # XPS (se cambia con --xps)
NX = 5                           # capas en el espesor del XPS
TP = 2 * mm                      # pads

SDR = dict(x=(20 * mm, 130 * mm), y=(20 * mm, 90 * mm), z=(TP, 20 * mm))
PWR = dict(x=(150 * mm, 235 * mm), y=(95 * mm, 175 * mm), z=(TP, 37 * mm))
CM5 = dict(x=(30 * mm, 85 * mm), y=(238 * mm, L - TP), z=(70 * mm, 110 * mm))
ANC = [(3 * mm, 13 * mm), (237 * mm, 247 * mm)]
CAB = dict(y=(115 * mm, 125 * mm), z=(70 * mm, 80 * mm))

xl = lineas(capas(-TA - TX, -TA, NX), [-TA, 0, L, L + TA], capas(L + TA, L + TA + TX, NX),
            SDR["x"], PWR["x"], CM5["x"], *ANC)
yl = lineas(capas(-TA - TX, -TA, NX), [-TA, 0, L, L + TA], capas(L + TA, L + TA + TX, NX), capas(L + TA, L + TA + TXB, NX),
            SDR["y"], PWR["y"], [L - TP, L], CM5["y"], *ANC, CAB["y"])
zl = lineas(capas(-TB - TX, -TB, NX), [-TB, 0, TP, Hc, Hc + TA], capas(Hc + TA, Hc + TA + TX, NX),
            SDR["z"], PWR["z"], CM5["z"], CAB["z"])


def dentro(c, caja):
    return all(caja[k][0] - 1e-9 <= c[i] <= caja[k][1] + 1e-9 for i, k in enumerate("xyz"))


def material(c):
    """Qué hay en el centro de la celda c = (x, y, z)."""
    x, y, z = c
    if y > L + TA + TXB:
        return None                                       # fuera de la espuma (cara de atrás más fina)
    en_cav = 0 < x < L and 0 < y < L and 0 < z < Hc
    if en_cav:
        for nombre, caja in (("SDR", SDR), ("PWR", PWR), ("CM5", CM5)):
            if dentro(c, caja):
                return nombre
        if dentro(c, dict(x=SDR["x"], y=SDR["y"], z=(0, TP))):
            return "PAD_SDR"
        if dentro(c, dict(x=PWR["x"], y=PWR["y"], z=(0, TP))):
            return "PAD_PWR"
        if dentro(c, dict(x=CM5["x"], y=(L - TP, L), z=CM5["z"])):
            return "PAD_CM5"
        return None                                       # aire de dentro: no se malla
    if -TA < x < L + TA and -TA < y < L + TA and -TB < z < Hc + TA:
        return "AL_ATRAS" if y > L else "AL"
    for (a, b) in ANC:                                    # anclajes bajo la base
        for (c2, d) in ANC:
            if a < x < b and c2 < y < d and z < -TB:
                return "ANC"
    if x > L + TA and CAB["y"][0] < y < CAB["y"][1] and CAB["z"][0] < z < CAB["z"][1]:
        return "CAB"
    return "XPS"


def montar(caso):
    """Escribe el .inp de CalculiX para un caso y devuelve la información para leer el resultado."""
    nx, ny, nz = len(xl), len(yl), len(zl)
    nid = lambda i, j, k: 1 + i + nx * (j + ny * k)
    mat = {}
    for i in range(nx - 1):
        for j in range(ny - 1):
            for k in range(nz - 1):
                c = ((xl[i] + xl[i + 1]) / 2, (yl[j] + yl[j + 1]) / 2, (zl[k] + zl[k + 1]) / 2)
                m = material(c)
                if m:
                    mat[(i, j, k)] = m
    eid = {key: n + 1 for n, key in enumerate(sorted(mat))}
    usados = set()
    conect = {}
    for (i, j, k) in mat:
        ns = [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
              nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]
        conect[(i, j, k)] = ns
        usados.update(ns)
    # Caras de cada hexaedro en CalculiX: S1 z-, S2 z+, S3 y-, S4 x+, S5 y+, S6 x-
    vec = {1: (0, 0, -1), 2: (0, 0, 1), 3: (0, -1, 0), 4: (1, 0, 0), 5: (0, 1, 0), 6: (-1, 0, 0)}
    film, rad_ext, rad_cav = [], [], []
    for (i, j, k), m in mat.items():
        for f, (di, dj, dk) in vec.items():
            vec_key = (i + di, j + dj, k + dk)
            if vec_key in mat:
                continue
            fuera = not (0 <= vec_key[0] < nx - 1 and 0 <= vec_key[1] < ny - 1 and 0 <= vec_key[2] < nz - 1)
            c = ((xl[vec_key[0]] + xl[vec_key[0] + 1]) / 2 if 0 <= vec_key[0] < nx - 1 else 9,
                 (yl[vec_key[1]] + yl[vec_key[1] + 1]) / 2 if 0 <= vec_key[1] < ny - 1 else 9,
                 (zl[vec_key[2]] + zl[vec_key[2] + 1]) / 2 if 0 <= vec_key[2] < nz - 1 else 9)
            if fuera or material(c) is None and not (0 < c[0] < L and 0 < c[1] < L and 0 < c[2] < Hc):
                if m == "ANC":
                    film.append((eid[(i, j, k)], f, caso["h_anc"]))
                elif m == "CAB":
                    film.append((eid[(i, j, k)], f, caso["h_cab"]))
                else:
                    film.append((eid[(i, j, k)], f, caso["h_ext"]))
                    rad_ext.append((eid[(i, j, k)], f))
            else:
                rad_cav.append((eid[(i, j, k)], f))
    k_pad = caso["k_pad"]
    props = {"AL": 167.0, "AL_ATRAS": 167.0 * T_ATRAS / TA, "XPS": 0.034, "SDR": 50.0, "PWR": 50.0, "CM5": 50.0, "ANC": 200.0, "CAB": 200.0,
             "PAD_SDR": k_pad["SDR"], "PAD_PWR": k_pad["PWR"], "PAD_CM5": k_pad["CM5"]}
    nombre = caso["nombre"] + SUFIJO
    caso["nombre"] = nombre
    with open(os.path.join(AQUI, nombre + ".inp"), "w", encoding="utf-8") as fo:
        fo.write("*HEADING\nECHO caja, " + nombre + "\n*NODE, NSET=NALL\n")
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    n = nid(i, j, k)
                    if n in usados:
                        fo.write(f"{n}, {xl[i]:.6f}, {yl[j]:.6f}, {zl[k]:.6f}\n")
        for m in props:
            keys = [key for key in mat if mat[key] == m]
            if not keys:
                continue
            fo.write(f"*ELEMENT, TYPE=DC3D8, ELSET=E_{m}\n")
            for key in keys:
                fo.write(f"{eid[key]}, " + ", ".join(map(str, conect[key])) + "\n")
        for m, kk in props.items():
            fo.write(f"*MATERIAL, NAME=M_{m}\n*CONDUCTIVITY\n{kk}\n*SOLID SECTION, ELSET=E_{m}, MATERIAL=M_{m}\n")
        for m in ("SDR", "PWR", "CM5", "AL"):
            nodos = sorted({n for key in mat if mat[key] in (m, m + "_ATRAS") for n in conect[key]})
            fo.write(f"*NSET, NSET=N_{m}\n")
            for a in range(0, len(nodos), 12):
                fo.write(", ".join(map(str, nodos[a:a + 12])) + "\n")
        fo.write("*PHYSICAL CONSTANTS, ABSOLUTE ZERO=-273.15, STEFAN BOLTZMANN=5.670E-8\n")
        # arranco de la temperatura de la caja que da el modelo de nodos: converge mucho antes que desde T_amb
        fo.write(f"*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, {caso['ref']['AL']}\n")
        # Con la radiación de cavidad converge despacio (cada iteración baja el error un 20 %), así que dejo
        # hacer muchas iteraciones por incremento en vez de que CalculiX parta el incremento en trozos.
        fo.write("*STEP, INC=200\n*CONTROLS, PARAMETERS=TIME INCREMENTATION\n4, 8, 9, 300, 10, 4, 12, 300\n"
                 "*HEAT TRANSFER, STEADY STATE\n1., 1.\n*DFLUX\n")
        for m in ("SDR", "PWR", "CM5"):
            vol = sum((xl[i + 1] - xl[i]) * (yl[j + 1] - yl[j]) * (zl[k + 1] - zl[k]) for (i, j, k) in mat if mat[(i, j, k)] == m)
            fo.write(f"E_{m}, BF, {caso['P'][m] / vol:.4f}\n")
        fo.write("*FILM\n")
        for e, f, h in film:
            fo.write(f"{e}, F{f}, {caso['T_amb']}, {h:.5f}\n")
        fo.write("*RADIATE\n")
        for e, f in rad_ext:
            fo.write(f"{e}, R{f}, {caso['T_amb']}, {caso['eps_ext']}\n")
        for e, f in rad_cav:
            fo.write(f"{e}, R{f}CR, {caso['T_amb']}, 0.8\n")
        fo.write("*NODE FILE\nNT\n*NODE PRINT, NSET=N_SDR\nNT\n*NODE PRINT, NSET=N_PWR\nNT\n*NODE PRINT, NSET=N_CM5\nNT\n*NODE PRINT, NSET=N_AL\nNT\n*END STEP\n")
    return dict(elementos=len(mat), nodos=len(usados), caras_cavidad=len(rad_cav), caras_fuera=len(rad_ext))


def leer_dat(nombre):
    """Lee el .dat: media, mínimo y máximo de la temperatura de cada conjunto de nodos."""
    res, actual = {}, None
    for linea in open(os.path.join(AQUI, nombre + ".dat")):
        if "temperatures for set" in linea:
            actual = linea.split("set")[1].split()[0].replace("N_", "")
            res[actual] = []
        elif actual and linea.strip() and linea.split()[0].isdigit():
            res[actual].append(float(linea.split()[1]))
    return {k: dict(media=round(float(np.mean(v)), 2), min=round(float(np.min(v)), 2), max=round(float(np.max(v)), 2))
            for k, v in res.items() if v}


def referencia(d, sc, T_amb, p, v, escala):
    """Lo mismo con el modelo de nodos de echo_termico.py (estacionario) y la h exterior que sale."""
    m = Modelo(d, sc)
    T = m.estacionario(T_amb, p, v, escala)
    T_sup = T[-1]
    h = h_conv(T_sup, T_amb, p, v, m.L_ext)
    return {"SDR": round(T[0], 2), "CM5": round(T[1], 2), "PWR": round(T[2], 2), "AL": round(T[m.nc], 2),
            "T_sup": round(T_sup, 2), "h_ext": round(h, 4)}


if __name__ == "__main__":
    from dataclasses import replace
    base = replace(Diseno(), esp_t=TX)
    A_pad = {"SDR": 0.110 * 0.070, "PWR": 0.085 * 0.080, "CM5": 0.055 * 0.040}
    G_pad = {"SDR": 7.5, "CM5": 5.0, "PWR": 2.0}
    k_pad = {c: G_pad[c] * TP / A_pad[c] for c in A_pad}
    casos = []
    df = para_frio(base)
    rf = referencia(df, FRIO, -57.0, 5.0, 0.2, 0.8)
    casos.append(dict(nombre="frio", T_amb=-57.0, h_ext=rf["h_ext"], eps_ext=0.9, ref=rf,
                      h_anc=0.10 / 4 / 1e-4, h_cab=0.05 / 1e-4, k_pad=k_pad,
                      P={"SDR": 4.0 * 0.8, "CM5": 9.0 * 0.8, "PWR": 3.0 * 0.8}))
    dc = para_calor(base)
    rc = referencia(dc, NOMINAL, 30.0, 10.0, 0.2, 1.2)
    casos.append(dict(nombre="tvac_caliente", T_amb=30.0, h_ext=rc["h_ext"], eps_ext=0.9, ref=rc,
                      h_anc=0.03 / 4 / 1e-4, h_cab=0.01 / 1e-4, k_pad=k_pad,
                      P={"SDR": 4.0 * 1.2, "CM5": 9.0 * 1.2, "PWR": 3.0 * 1.2}))
    if "--solo" in sys.argv:
        casos = [c for c in casos if c["nombre"] == sys.argv[sys.argv.index("--solo") + 1]]
    salida = {}
    for c in casos:
        info = montar(c)
        if SOLO_INP:
            print(c["nombre"] + ".inp escrito", info)
            continue
        r = subprocess.run([CCX, "-i", c["nombre"]], cwd=AQUI, capture_output=True, text=True)
        ok = "Job finished" in r.stdout
        res = leer_dat(c["nombre"]) if ok else {}
        salida[c["nombre"]] = {"malla": info, "h_ext": c["h_ext"], "k_pads": {k: round(v, 3) for k, v in k_pad.items()},
                               "calculix": res, "echo_termico": c["ref"], "ok": ok}
        print(c["nombre"], info, "ok" if ok else "FALLO")
        if ok:
            for comp in ("SDR", "CM5", "PWR", "AL"):
                print(f"  {comp:4s} CalculiX media {res[comp]['media']:7.2f} (min {res[comp]['min']:7.2f}, max {res[comp]['max']:7.2f})"
                      f"   echo_termico {c['ref'][comp]:7.2f}")
        else:
            print(r.stdout[-2000:])
    os.makedirs(os.path.join(AQUI, "out"), exist_ok=True)
    fich = os.path.join(AQUI, "out", "calculix%s.json" % SUFIJO)
    previo = json.load(open(fich, encoding="utf-8")) if os.path.exists(fich) else {}
    previo.update(salida)                      # con --solo se conserva el otro caso
    json.dump(previo, open(fich, "w", encoding="utf-8"), indent=1)

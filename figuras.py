"""Gráficas de las simulaciones que no sacan gráfica propia.

Antes hay que ejecutar los scripts (cada uno deja sus resultados en su carpeta out/).
Este script lee esos resultados y, donde hace falta ver la evolución en el tiempo o en el
espacio, vuelve a llamar a las funciones de los scripts. Guarda todo en figuras/.
Uso: python figuras.py   (desde la carpeta echo-simulaciones)
"""
import json
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(AQUI, "termico"))
sys.path.insert(0, os.path.join(AQUI, "estructura"))
os.makedirs(os.path.join(AQUI, "figuras"), exist_ok=True)


def leer(ruta):
    return json.load(open(os.path.join(AQUI, ruta), encoding="utf-8"))


def guardar(fig, nombre):
    fig.tight_layout()
    fig.savefig(os.path.join(AQUI, "figuras", nombre), dpi=130)
    plt.close(fig)


# 1) Convergencia: capas de espuma, paso de tiempo y balance de energía
cv = leer("termico/out/convergencia.json")
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
capas = [int(k) for k in cv["capas"]]
ax[0].plot(capas, [cv["capas"][str(n)]["frio_min"] for n in capas], "o-", label="mínima en frío")
ax[0].set_xscale("log"); ax[0].minorticks_off(); ax[0].set_xticks(capas, [str(n) for n in capas])
ax[0].set_xlabel("Capas de espuma"); ax[0].set_ylabel("Mínima en frío (°C)", color="tab:blue"); ax[0].set_title("Frío (azul) y TVAC (rojo) según las capas")
ax0b = ax[0].twinx()
ax0b.plot(capas, [cv["capas"][str(n)]["tvac_max"] for n in capas], "s--", color="tab:red")
ax0b.set_ylabel("Máxima en TVAC (°C)", color="tab:red")
pasos = [int(k) for k in cv["paso"]]
ax[1].plot(pasos, [cv["paso"][str(p)] for p in pasos], "o-")
ax[1].set_xlabel("Paso máximo del integrador (s)"); ax[1].set_ylabel("°C"); ax[1].set_title("Mínima en frío según el paso")
_m = sum(cv["paso"].values()) / len(cv["paso"]); ax[1].set_ylim(_m - 0.75, _m + 0.75)
b = cv["balance"]
ax[2].bar(["Entra\n(potencia)", "Anclajes\ny cables", "Convección", "Radiación"],
          [b["P_W"], b["puentes_W"], b["conv_W"], b["rad_W"]], color=["tab:green", "0.5", "tab:blue", "tab:orange"])
ax[2].set_ylabel("W"); ax[2].set_title(f"Balance de energía (error {b['error_pct']:.3f} %)")
for a in ax:
    a.grid(alpha=0.3)
guardar(fig, "convergencia.png")

# 2) Termostato de la SDR
tm = leer("termico/out/termostato.json")
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for nombre, filas in tm.items():
    P = [f["P_max"] for f in filas]
    ax[0].plot(P, [f["SDR_min_vuelo"] for f in filas], "o-", label=nombre)
    ax[1].plot(P, [f["energia_Wh"] for f in filas], "o-", label=nombre)
ax[0].axhline(0, color="r", lw=1); ax[0].text(0.2, 1, "0 °C (SDR comercial)", color="r", fontsize=8)
ax[0].set_xlabel("Potencia del calefactor (W)"); ax[0].set_ylabel("°C"); ax[0].set_title("SDR: mínima en vuelo")
ax[1].set_xlabel("Potencia del calefactor (W)"); ax[1].set_ylabel("Wh"); ax[1].set_title("Energía que gasta el calefactor")
for a in ax:
    a.grid(alpha=0.3); a.legend(fontsize=8)
guardar(fig, "termostato.png")

# 3) Humedad: de dónde sale el agua y cómo entra el vapor en la bajada
import humedad as hu
hj = leer("termico/out/humedad.json")
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
etiquetas = ["Cierre en hangar\n(20 °C, 60 %)", "Cierre fuera\n(5 °C, saturado)", "Bajada\n−14,4 °C", "Bajada\n−32,3 °C", "Bajada\n−45,1 °C"]
valores = [hj["cierre_hangar"]["escarcha_subida_max_g"], hj["cierre_fuera_5C_saturado"]["escarcha_subida_max_g"],
           hj["bajada_nominal"]["escarcha_g"], hj["bajada_peor_frio"]["escarcha_g"], hj["bajada_extremo"]["escarcha_g"]]
ax[0].bar(etiquetas, valores, color=["tab:blue", "tab:blue", "tab:orange", "tab:orange", "tab:orange"])
ax[0].set_ylabel("g de agua que se queda como escarcha"); ax[0].set_title(f"Agua dentro de la caja (peor total {hj['agua_total_peor_g']} g)")
ax[0].tick_params(axis="x", labelsize=8)
for Tc, col in ((-14.4, "tab:green"), (-32.3, "tab:orange"), (-45.1, "tab:red")):
    z, acum, Tk = 27000.0, 0.0, Tc + 273.15
    zs, vs = [], []
    while z > 0:
        z2 = max(0.0, z - 10.0)
        dm = hu.V * (hu.p_std(z2) - hu.p_std(z)) / (hu.RA * Tk)
        e = hu.e_sat(hu.T_aire(z2))
        acum += dm * 0.622 * e / (hu.p_std(z2) - 0.378 * e) * 1000
        zs.append(z2 / 1000); vs.append(acum)
        z = z2
    ax[1].plot(vs, zs, color=col, label=f"caja a {Tc} °C")
ax[1].set_xlabel("Vapor que ha entrado (g, acumulado)"); ax[1].set_ylabel("Altitud (km)")
ax[1].set_title("Bajada con aire saturado: la mayor parte entra al final")
for a in ax:
    a.grid(alpha=0.3)
ax[1].legend(fontsize=8)
guardar(fig, "humedad.png")

# 4) Condensación: margen placa − pared en el tiempo y calentamiento al recuperar
import condensacion as co
from echo_termico import Diseno, NOMINAL, FRIO, para_frio, Modelo
from scipy.integrate import solve_ivp
d = para_frio(Diseno())
fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
for sc, ls in ((NOMINAL, "--"), (FRIO, "-")):
    for apagar, col in ((False, "tab:green"), (True, "tab:red")):
        t, Y, m, _ = co.analizar(d, sc, apagar)
        margen = Y[:m.nc].min(axis=0) - Y[m.nc]
        ax[0].plot(t, margen, ls=ls, color=col, lw=1.2,
                   label=f"{sc.nombre.split(' (')[0]}, {'apagada al cortar' if apagar else 'encendida'}")
ax[0].axhline(0, color="k", lw=0.8)
ax[0].set_ylim(-1.0, 1.0); ax[0].set_xlabel("Horas desde el lanzamiento"); ax[0].set_ylabel("T placa − T pared (K)")
ax[0].set_title("Negativo = la placa es lo más frío (riesgo)"); ax[0].legend(fontsize=7)
t, Y, m, _ = co.analizar(d, FRIO, False)
i = int(np.argmin(abs(t - (FRIO.t_fin_flot + FRIO.descenso_h + 2.0))))
m2 = Modelo(d, FRIO)
m2.entorno_fijo = (co.T_SALA, 1013.25, 0.2, co.T_SALA)
m2.potencias = lambda t_h: [0.0] * m2.nc
ts = np.arange(0, 4 * 3600 + 1, 60)
sol = solve_ivp(m2.derivadas, (0, ts[-1]), Y[:, i], t_eval=ts, method="LSODA", max_step=60)
for j, c in enumerate(d.componentes):
    ax[1].plot(sol.t / 3600, sol.y[j], label=c.nombre)
ax[1].plot(sol.t / 3600, sol.y[m2.nc], color="k", label="Pared Al")
td = co.rocio(co.T_SALA, co.HR_SALA)
ax[1].axhline(td + 2, color="tab:blue", ls=":"); ax[1].text(2.6, td + 3, f"rocío de la sala + 2 K = {td + 2:.1f} °C", fontsize=8)
ax[1].set_xlabel("Horas en la sala"); ax[1].set_ylabel("°C"); ax[1].set_title("Recuperación, peor caso frío: caja cerrada en sala a 20 °C")
ax[1].legend(fontsize=8)
for a in ax:
    a.grid(alpha=0.3)
guardar(fig, "condensacion.png")

# 5) Placa base: flecha con la carga real por piezas
import placa_base as pb
N = 100
h = pb.a / (N + 1)
xs = (np.arange(N) + 1) * h * 1000
X, Yg = np.meshgrid(xs, xs)
q = np.full((N, N), pb.FOS * 0.34 * 10 * pb.g / pb.a ** 2)
piezas = {"SDR": (20, 20, 110, 70, 0.25), "Potencia": (150, 95, 85, 80, 0.15), "Spine board": (15, 225, 220, 15, 0.38)}
for nombre, (x0, y0, an, fo, masa) in piezas.items():
    dentro = (X >= x0) & (X <= x0 + an) & (Yg >= y0) & (Yg <= y0 + fo)
    q[dentro] += pb.FOS * masa * 10 * pb.g / (dentro.sum() * h ** 2)
W, sig, _ = pb.dif_finitas(q, N)
pj = leer("estructura/out/placa_base.json")
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
im = ax[0].imshow(W * 1000, origin="lower", extent=[0, 250, 0, 250], cmap="viridis")
for nombre, (x0, y0, an, fo, _) in piezas.items():
    ax[0].add_patch(plt.Rectangle((x0, y0), an, fo, fill=False, ec="w", lw=1))
    ax[0].text(x0 + 3, y0 + 3, nombre, color="w", fontsize=8)
fig.colorbar(im, ax=ax[0], label="flecha (mm)")
ax[0].set_title("Placa base 2 mm, carga real por piezas (10 g, FOS 2)"); ax[0].set_xlabel("mm"); ax[0].set_ylabel("mm")
met = ["A mano\n(Timoshenko)", "Navier", "Dif. finitas\n100×100", "Carga real\npor piezas"]
ws = [pj["mano"]["w_mm"], pj["navier"]["w_mm"], pj["dif_finitas"]["100"]["w_mm"], pj["piezas"]["w_mm"]]
ss = [pj["mano"]["sigma_MPa"], pj["navier"]["sigma_MPa"], pj["dif_finitas"]["100"]["sigma_MPa"], pj["piezas"]["sigma_MPa"]]
ax[1].bar(np.arange(4) - 0.2, ws, 0.4, label="flecha (mm)")
ax1b = ax[1].twinx()
ax1b.bar(np.arange(4) + 0.2, ss, 0.4, color="tab:orange", label="tensión (MPa)")
ax[1].set_xticks(range(4), met, fontsize=8); ax[1].set_ylabel("flecha (mm)"); ax1b.set_ylabel("tensión (MPa)", color="tab:orange")
ax[1].set_title("Los cuatro métodos dan lo mismo (límite 276 MPa)")
guardar(fig, "placa_base.png")

# 6) Modos de la caja y 7) choque
mo = leer("estructura/out/modos_caja.json")
ch = leer("estructura/out/choque.json")
fig, ax = plt.subplots(1, 3, figsize=(15, 4))
ax[0].bar([f"{i + 1}\n{md['movimiento']}" for i, md in enumerate(mo["modos"])], [md["f_Hz"] for md in mo["modos"]])
ax[0].set_ylabel("Hz"); ax[0].set_title("Modos de la caja sobre los 4 tacos"); ax[0].tick_params(axis="x", labelsize=8)
for clave, col, lab in (("vertical_10g", "tab:blue", "vertical 10 g"), ("horizontal_5g", "tab:orange", "horizontal 5 g")):
    tau = [f["tau_ms"] for f in ch[clave]]
    ax[1].plot(tau, [f["a_cdg_g"] for f in ch[clave]], "o-", color=col, label=lab)
    ax[2].plot(tau, [f["F_taco_N"] for f in ch[clave]], "o-", color=col, label=lab)
for a, y, ttl in ((ax[1], "g en el c.d.g.", "Aceleración que llega a la caja"), (ax[2], "N", "Fuerza en el taco más cargado")):
    a.set_xscale("log"); a.set_xlabel("Duración del golpe (ms)"); a.set_ylabel(y); a.set_title(ttl); a.legend(fontsize=8)
for a in ax:
    a.grid(alpha=0.3)
guardar(fig, "modos_choque.png")

# 8) Antena: tensión en el peor tornillo según la dirección de la carga, y amplificación del golpe
import antena as an
an_j = leer("estructura/out/antena.json")
fig = plt.figure(figsize=(12, 4.4))
axp = fig.add_subplot(1, 2, 1, projection="polar")
for sentido, col, lab in ((1, "tab:red", "10 g tirando hacia abajo"), (-1, "tab:blue", "10 g hacia arriba")):
    angs, tens = [], []
    for phi in range(0, 361, 5):
        p = math.radians(phi)
        Fx, Fy = an.FOS * an.m_total * 5 * an.g * math.cos(p), an.FOS * an.m_total * 5 * an.g * math.sin(p)
        Fz = sentido * an.FOS * an.m_total * 10 * an.g
        Mx, My = Fy * an.h, Fx * an.h
        t = max(Fz / 4 + (My * sx * an.a_torn + Mx * sy * an.a_torn) / (4 * an.a_torn ** 2) for sx in (-1, 1) for sy in (-1, 1))
        angs.append(p); tens.append(t)
    axp.plot(angs, tens, color=col, label=lab)
axp.set_title("Peor tornillo M4 (N) según la dirección de los 5 g", fontsize=10); axp.legend(fontsize=7, loc="lower left")
ax2 = fig.add_subplot(1, 2, 2)
ax2.plot([a["tau_ms"] for a in an_j["golpe"]], [a["amplificacion"] for a in an_j["golpe"]], "o-")
ax2.set_xscale("log"); ax2.minorticks_off()
ax2.set_xticks([a["tau_ms"] for a in an_j["golpe"]], [f"{a['tau_ms']:.0f}" for a in an_j["golpe"]])
ax2.set_xlabel("Duración del golpe (ms)"); ax2.set_ylabel("Amplificación")
ax2.set_title(f"Golpe lateral de 5 g sobre la antena (f = {an_j['f_antena_Hz']:.0f} Hz)"); ax2.grid(alpha=0.3)
guardar(fig, "antena.png")

# 9) Venteo: diferencia de presión máxima en cada caso
ve = leer("estructura/out/venteo.json")
casos = list(ve.keys())
fig, ax = plt.subplots(figsize=(9, 4.2))
x = np.arange(len(casos))
ax.bar(x - 0.2, [ve[c]["subida"]["dp_max_Pa"] for c in casos], 0.4, label="subida")
ax.bar(x + 0.2, [ve[c]["bajada"]["dp_max_Pa"] for c in casos], 0.4, label="bajada")
ax.set_ylabel("Δp máxima (Pa)")
ax.set_xticks(x, casos, fontsize=9)
ax.axhline(2, color="k", ls=":"); ax.text(-0.4, 2.03, "2 Pa", fontsize=8); ax.set_ylim(0, 2.3)
ax.set_title("Diferencia de presión máxima entre dentro y fuera de la caja"); ax.legend(); ax.grid(alpha=0.3, axis="y")
guardar(fig, "venteo.png")

print("Gráficas guardadas en", os.path.join(AQUI, "figuras"))

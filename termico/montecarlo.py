"""Monte Carlo del modelo térmico.

Los datos que no sé seguro (k del XPS, anclajes, cables, pads, emisividad, entorno de la
góndola, potencia...) los sorteo dentro de un rango razonable y repito la simulación muchas
veces. Así se ve si las conclusiones aguantan aunque algún dato esté mal.

Salida: out/montecarlo_30mm.json, out/montecarlo_30mm.png (con el espesor en el nombre) y un resumen por pantalla.
Uso: python montecarlo.py [N] [espesor_mm]      (por defecto N = 1000 y 25 mm de XPS, el diseño final)
"""
import json
import os
import sys

import numpy as np
from echo_termico import Diseno, FRIO, NOMINAL, Modelo, replace, resumen

N = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
ESP = float(sys.argv[2]) / 1000 if len(sys.argv) > 2 else 0.025
rng = np.random.default_rng(2026)          # semilla fija para que salga siempre lo mismo
base = Diseno(esp_t=ESP)

# Rangos (uniformes salvo los anclajes, que van en escala logarítmica porque no sé ni el orden)
RANGOS = {
    "esp_k":        (0.030, 0.040),   # W/m·K, ficha 0,034; en frío baja, con humedad sube
    "esp_rho":      (28.0, 38.0),     # kg/m³
    "g_anclaje":    (0.03, 0.30),     # W/K, a mano sale 0,03; en el modelo uso 0,10
    "g_cables":     (0.005, 0.10),    # W/K, a mano sale 0,006
    "mult_pads":    (0.5, 1.5),       # multiplica la G de los pads
    "eps_ext":      (0.80, 0.95),
    "caja_masa":    (0.80, 1.20),     # kg
    # entorno del peor caso frío
    "t_flot_ext":   (-70.0, -60.0),   # °C
    "desfase":      (5.0, 13.0),      # K
    "p_flot":       (5.0, 15.0),      # hPa
    "pot_frio":     (0.8, 1.0),       # escala de potencia en frío
    "pot_tvac":     (1.0, 1.2),       # escala de potencia en el TVAC
}


def sortear():
    s = {}
    for k, (a, b) in RANGOS.items():
        if k in ("g_anclaje", "g_cables"):
            s[k] = float(np.exp(rng.uniform(np.log(a), np.log(b))))
        else:
            s[k] = float(rng.uniform(a, b))
    return s


def evaluar(s):
    comps = [replace(c, g_cond=c.g_cond * s["mult_pads"]) for c in base.componentes]
    d = replace(base, esp_k=s["esp_k"], esp_rho=s["esp_rho"], g_anclaje=s["g_anclaje"],
                g_cables=s["g_cables"], eps_ext=s["eps_ext"], caja_masa=s["caja_masa"], componentes=comps)
    sc = replace(FRIO, t_flot_ext=s["t_flot_ext"], desfase_gondola=s["desfase"], p_flot=s["p_flot"],
                 escala_pot=s["pot_frio"])
    _, _, _, r = resumen(d, sc)
    t_frio = min(r["SDR"]["min"], r["OBC"]["min"])
    T = Modelo(d, NOMINAL).estacionario(30.0, 10.0, escala_pot=s["pot_tvac"])
    t_tvac = float(max(T[0], T[1]))
    return t_frio, t_tvac


if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    muestras, frio, tvac = [], [], []
    for i in range(N):
        s = sortear()
        a, b = evaluar(s)
        muestras.append(s); frio.append(a); tvac.append(b)
    frio, tvac = np.array(frio), np.array(tvac)

    # qué dato pesa más: correlación de rangos (Spearman) entre cada dato y cada resultado
    def spearman(x, y):
        rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
        return float(np.corrcoef(rx, ry)[0, 1])
    pesos = {k: {"frio": spearman([m[k] for m in muestras], frio),
                 "tvac": spearman([m[k] for m in muestras], tvac)} for k in RANGOS}

    res = {
        "N": N,
        "frio_min": {"media": float(frio.mean()), "p5": float(np.percentile(frio, 5)),
                     "p50": float(np.percentile(frio, 50)), "p95": float(np.percentile(frio, 95)),
                     "peor": float(frio.min()), "prob_bajo_m40": float((frio < -40).mean()),
                     "prob_bajo_m20": float((frio < -20).mean())},
        "tvac_max": {"media": float(tvac.mean()), "p5": float(np.percentile(tvac, 5)),
                     "p50": float(np.percentile(tvac, 50)), "p95": float(np.percentile(tvac, 95)),
                     "peor": float(tvac.max()), "prob_sobre_85": float((tvac > 85).mean()),
                     "prob_sobre_70": float((tvac > 70).mean())},
        "correlaciones": pesos,
    }
    tag = f"{ESP*1000:.0f}mm"
    res["espesor_mm"] = ESP * 1000
    json.dump(res, open(f"out/montecarlo_{tag}.json", "w", encoding="utf-8"), indent=1)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    ax[0].hist(frio, bins=40, color="tab:blue"); ax[0].axvline(-40, color="purple"); ax[0].axvline(-20, color="r", ls="--")
    ax[0].set_title("Peor caso frío: placa más fría (°C)"); ax[0].set_xlabel("°C")
    ax[1].hist(tvac, bins=40, color="tab:red"); ax[1].axvline(85, color="purple"); ax[1].axvline(70, color="r", ls="--")
    ax[1].set_title("TVAC +30 °C / 10 mbar: placa más caliente (°C)"); ax[1].set_xlabel("°C")
    fig.suptitle(f"Monte Carlo, XPS {ESP*1000:.0f} mm, {N} simulaciones"); fig.tight_layout(); fig.savefig(f"out/montecarlo_{tag}.png", dpi=130)

    f, t = res["frio_min"], res["tvac_max"]
    print(f"N = {N}, XPS {ESP*1000:.0f} mm")
    print(f"Frío: media {f['media']:.1f} °C, p5 {f['p5']:.1f}, p95 {f['p95']:.1f}, peor {f['peor']:.1f}, "
          f"P(< -40) = {100*f['prob_bajo_m40']:.1f} %, P(< -20) = {100*f['prob_bajo_m20']:.1f} %")
    print(f"TVAC: media {t['media']:.1f} °C, p5 {t['p5']:.1f}, p95 {t['p95']:.1f}, peor {t['peor']:.1f}, "
          f"P(> 85) = {100*t['prob_sobre_85']:.1f} %, P(> 70) = {100*t['prob_sobre_70']:.1f} %")
    for k, v in sorted(pesos.items(), key=lambda kv: -abs(kv[1]["frio"])):
        print(f"  {k:12s} frío {v['frio']:+.2f}   TVAC {v['tvac']:+.2f}")

"""Mapa espesor de XPS x conductancia de los anclajes (caso A).

El Monte Carlo dice que el dato que más pesa es la conductancia de los anclajes, y que
afecta al revés en frío y en caliente: si los anclajes conducen poco, la caja está mejor
en frío pero peor en el TVAC. Aquí barro los dos a la vez para ver qué espesor elegir
según lo que salga al medir los anclajes.

Cables: 0,01 W/K cuando los anclajes son < 0,1 W/K (cuenta a mano) y 0,05 W/K si no.
Salida: out/mapa_espesor_anclajes.json y .png
"""
import json
import os

import numpy as np
from echo_termico import Diseno, FRIO, NOMINAL, Modelo, replace, resumen

ESPESORES = [0.020, 0.025, 0.030, 0.035, 0.040, 0.050]
ANCLAJES = [0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20, 0.30]

if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    frio = np.zeros((len(ESPESORES), len(ANCLAJES)))
    tvac = np.zeros_like(frio)
    for i, e in enumerate(ESPESORES):
        for j, g in enumerate(ANCLAJES):
            d = replace(Diseno(), esp_t=e, g_anclaje=g, g_cables=0.01 if g < 0.1 else 0.05)
            _, _, _, r = resumen(d, FRIO)
            frio[i, j] = min(r["SDR"]["min"], r["OBC"]["min"])
            T = Modelo(d, NOMINAL).estacionario(30.0, 10.0, escala_pot=1.2)
            tvac[i, j] = max(T[0], T[1])
    ok = (frio > -40) & (tvac < 85)
    margen = np.minimum(frio + 40, 85 - tvac)          # el margen más pequeño de los dos
    json.dump({"espesores_mm": [e * 1000 for e in ESPESORES], "anclajes_WK": ANCLAJES,
               "frio_min": frio.round(1).tolist(), "tvac_max": tvac.round(1).tolist(),
               "cumple": ok.tolist(), "margen_min": margen.round(1).tolist()},
              open("out/mapa_espesor_anclajes.json", "w", encoding="utf-8"), indent=1)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 5))
    im = ax.imshow(margen, cmap="RdYlGn", vmin=-10, vmax=15, aspect="auto", origin="lower")
    for i in range(len(ESPESORES)):
        for j in range(len(ANCLAJES)):
            ax.text(j, i, f"{frio[i, j]:.0f} / {tvac[i, j]:.0f}", ha="center", va="center", fontsize=7)
    ax.set_xticks(range(len(ANCLAJES)), [str(g) for g in ANCLAJES]); ax.set_xlabel("Conductancia de los 4 anclajes (W/K)")
    ax.set_yticks(range(len(ESPESORES)), [f"{e*1000:.0f}" for e in ESPESORES]); ax.set_ylabel("XPS (mm)")
    ax.set_title("Placa más fría en el peor caso frío / más caliente en TVAC +20 % (°C)\ncolor = margen más pequeño frente a −40 / +85 °C")
    fig.colorbar(im, label="margen (°C)"); fig.tight_layout(); fig.savefig("out/mapa_espesor_anclajes.png", dpi=130)

    print("filas: XPS (mm); columnas: anclajes (W/K); celda: frío / TVAC (°C), * = no cumple")
    print("        " + "".join(f"{g:>12}" for g in ANCLAJES))
    for i, e in enumerate(ESPESORES):
        print(f"{e*1000:5.0f} mm" + "".join(f"{frio[i,j]:6.1f}/{tvac[i,j]:4.1f}{'' if ok[i,j] else '*'}".rjust(12) for j in range(len(ANCLAJES))))

"""Dibuja el resultado de CalculiX sin abrir ningún programa: lee el .frd (nodos y temperaturas)
y pinta dos mapas: la pared de atrás (donde va el CM5) vista desde dentro y un corte horizontal
a la altura del CM5. Sirve para comprobar rápido que el cálculo tiene sentido.
Uso: python ver_frd.py tvac_caliente_xps25-15_pared4_malla20 [otro_caso ...]   (sin la extensión .frd)
Guarda out/<caso>.png
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))


def leer_frd(nombre):
    """Devuelve dict nodo -> (x, y, z) y dict nodo -> temperatura (último resultado del fichero)."""
    xyz, temp = {}, {}
    modo = None
    for linea in open(os.path.join(AQUI, nombre + ".frd")):
        if linea.startswith("    2C"):
            modo = "nodos"
            continue
        if "NDTEMP" in linea:
            modo, temp = "temp", {}            # si hay varios incrementos me quedo con el último
            continue
        if linea.startswith(" -3"):
            modo = None
            continue
        if linea.startswith(" -1") and modo in ("nodos", "temp"):
            n = int(linea[3:13])
            if modo == "nodos":
                xyz[n] = (float(linea[13:25]), float(linea[25:37]), float(linea[37:49]))
            else:
                temp[n] = float(linea[13:25])
    return xyz, temp


def dibujar(nombre):
    xyz, temp = leer_frd(nombre)
    ids = [n for n in temp if n in xyz]
    P = np.array([xyz[n] for n in ids]) * 1000      # mm
    T = np.array([temp[n] for n in ids])
    L = 250.0
    fig, axs = plt.subplots(1, 2, figsize=(13, 5))
    # 1) Pared de atrás vista desde dentro: nodos en la cara interior (y = 250 mm)
    m = np.isclose(P[:, 1], L, atol=0.01) & (P[:, 0] > -0.5) & (P[:, 0] < L + 0.5) & (P[:, 2] > -0.5) & (P[:, 2] < 150.5)
    sc = axs[0].tricontourf(P[m, 0], P[m, 2], T[m], levels=20, cmap="inferno")
    axs[0].add_patch(plt.Rectangle((30, 70), 55, 40, fill=False, ec="c", lw=2))
    axs[0].text(57.5, 113, "CM5", color="c", ha="center")
    axs[0].set_title("Pared de atrás, cara de dentro (°C)")
    axs[0].set_xlabel("x (mm)"); axs[0].set_ylabel("z (mm)"); axs[0].set_aspect("equal")
    fig.colorbar(sc, ax=axs[0])
    # 2) Corte horizontal a la altura del CM5 (z = 90 mm, el nodo más cercano)
    zs = np.unique(np.round(P[:, 2], 3))
    zc = zs[np.argmin(abs(zs - 90.0))]
    m = np.isclose(P[:, 2], zc, atol=0.01)
    sc = axs[1].scatter(P[m, 0], P[m, 1], c=T[m], cmap="inferno", s=40, marker="s")
    axs[1].set_title(f"Corte horizontal a z = {zc:.0f} mm (°C): espuma, chapa y CM5")
    axs[1].set_xlabel("x (mm)"); axs[1].set_ylabel("y (mm)"); axs[1].set_aspect("equal")
    fig.colorbar(sc, ax=axs[1])
    fig.suptitle(f"{nombre}: mín {T.min():.1f} °C, máx {T.max():.1f} °C")
    fig.tight_layout()
    os.makedirs(os.path.join(AQUI, "out"), exist_ok=True)
    fig.savefig(os.path.join(AQUI, "out", nombre + ".png"), dpi=120)
    print(nombre, "->", os.path.join("out", nombre + ".png"), f"(máx {T.max():.1f} °C)")


if __name__ == "__main__":
    for caso in sys.argv[1:] or ["tvac_caliente_xps25-15_pared4_malla20"]:
        dibujar(caso)

"""Modos de vibración de la caja como sólido rígido sobre los 4 tacos (6 grados de libertad).

En el informe (5.5) solo saco el modo vertical: f = 40,5 Hz. Aquí monto la matriz de rigidez
completa de los 4 tacos (rigidez vertical y lateral de cada uno, colocados en las esquinas
y por debajo del centro de gravedad) y la de masa e inercias de la caja, y saco los 6 modos.
Los modos laterales vienen acoplados con el cabeceo porque los tacos están por debajo del c.d.g.

Datos (diseño final): m = 3,3 kg, caja con XPS de 25 mm (15 atrás), 300 x 294 x 200 mm (inercias de bloque
macizo), tacos de silicona Ø25 x 20 a ±117 mm, c.d.g. 100 mm por encima de la cara de arriba de los tacos.
"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh

m = 3.3                                  # kg, masa de diseño (cargas.py)
Lx, Ly, Lz = 0.300, 0.294, 0.200         # medidas de fuera de la caja con el XPS
Ix = m * (Ly ** 2 + Lz ** 2) / 12
Iy = m * (Lx ** 2 + Lz ** 2) / 12
Iz = m * (Lx ** 2 + Ly ** 2) / 12

G, A, h = 0.6e6, np.pi * 0.0125 ** 2, 0.020        # goma
S = 0.0125 / (2 * h)
kz = 3 * G * (1 + 2 * 0.5 * S ** 2) * A / h       # vertical por taco
ks = G * A / h                                     # lateral (cortante) por taco
s2 = 0.117                                         # mitad de la separación entre tornillos
zc = 0.100                                         # c.d.g. por encima de la cara superior del taco

M = np.diag([m, m, m, Ix, Iy, Iz])
K = np.zeros((6, 6))
for sx in (-1, 1):
    for sy in (-1, 1):
        r = np.array([sx * s2, sy * s2, -zc])          # posición del taco respecto al c.d.g.
        kloc = np.diag([ks, ks, kz])
        # movimiento del punto: u = u0 + θ x r  ->  u = T q, con q = (ux, uy, uz, θx, θy, θz)
        Tm = np.zeros((3, 6))
        Tm[:, :3] = np.eye(3)
        Tm[:, 3:] = -np.array([[0, -r[2], r[1]], [r[2], 0, -r[0]], [-r[1], r[0], 0]])
        K += Tm.T @ kloc @ Tm

if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    w2, V = eigh(K, M)
    f = np.sqrt(np.abs(w2)) / (2 * np.pi)
    nombres = ["ux", "uy", "uz", "θx", "θy", "θz"]
    modos = []
    for i in range(6):
        v = V[:, i] / np.max(np.abs(V[:, i]))
        dominantes = [nombres[j] for j in np.argsort(-np.abs(v))[:2] if abs(v[j]) > 0.2]
        modos.append({"f_Hz": round(float(f[i]), 1), "movimiento": " + ".join(dominantes)})
    res = {"kz_taco_kN_m": kz / 1e3, "ks_taco_kN_m": ks / 1e3, "modos": modos,
           "f_vertical_simple_Hz": float(np.sqrt(4 * kz / m) / (2 * np.pi)),
           "f_lateral_sin_cabeceo_Hz": float(np.sqrt(4 * ks / m) / (2 * np.pi))}
    json.dump(res, open("out/modos_caja.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(f"Taco: k vertical {kz/1e3:.1f} kN/m, k lateral {ks/1e3:.1f} kN/m")
    print(f"Vertical a mano: {res['f_vertical_simple_Hz']:.1f} Hz; lateral sin cabeceo: {res['f_lateral_sin_cabeceo_Hz']:.1f} Hz")
    for i, md in enumerate(modos, 1):
        print(f"  modo {i}: {md['f_Hz']:6.1f} Hz  ({md['movimiento']})")

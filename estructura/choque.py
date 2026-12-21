"""Choque al aterrizar o al abrirse el paracaídas: la góndola recibe un pulso de medio seno
(10 g en vertical o 5 g en horizontal) y miro qué le llega a la caja sobre los tacos.

Uso el modelo de 6 grados de libertad de modos_caja.py con amortiguamiento del 10 % (silicona)
y pruebo varias duraciones del pulso, porque no sé cuánto dura el golpe real. Resultado:
- aceleración máxima en el c.d.g. de la caja (lo que "nota" la electrónica)
- cuánto se aplasta o se desplaza el taco más cargado (tiene 20 mm de alto y 20 mm de hueco al perfil)
- fuerza máxima en el taco más cargado
"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from modos_caja import M, K, kz, ks, s2, zc

g = 9.81
ZETA = 0.10
w2, V = eigh(K, M)
wn = np.sqrt(w2)
# amortiguamiento modal: C = M V diag(2 ζ ω) V^T M
C = M @ V @ np.diag(2 * ZETA * wn) @ V.T @ M

ESQUINAS = [np.array([sx * s2, sy * s2, -zc]) for sx in (-1, 1) for sy in (-1, 1)]


def desplaz_punto(q, r):
    return q[:3] + np.cross(q[3:], r)


def pulso(amp, tau):
    return lambda t: amp * np.sin(np.pi * t / tau) if 0 <= t <= tau else 0.0


def simular(direccion, amp_g, tau):
    r = np.zeros(6); r[direccion] = 1.0
    ab = pulso(amp_g * g, tau)
    Minv = np.linalg.inv(M)

    def f(t, y):
        q, v = y[:6], y[6:]
        acc = Minv @ (-C @ v - K @ q) - r * ab(t)
        return np.concatenate([v, acc])
    t_fin = tau + 0.3
    ts = np.linspace(0, t_fin, 6000)
    sol = solve_ivp(f, (0, t_fin), np.zeros(12), t_eval=ts, max_step=tau / 50, rtol=1e-8, atol=1e-10)
    q = sol.y[:6]
    acc_abs = np.array([Minv @ (-C @ sol.y[6:, k] - K @ q[:, k]) for k in range(len(ts))]).T
    a_cg = np.max(np.abs(acc_abs[direccion])) / g
    dmax_v = dmax_h = Fmax = 0.0
    for rr in ESQUINAS:
        d = np.array([desplaz_punto(q[:, k], rr) for k in range(len(ts))])
        dmax_v = max(dmax_v, np.max(np.abs(d[:, 2])))
        dmax_h = max(dmax_h, np.max(np.hypot(d[:, 0], d[:, 1])))
        Fmax = max(Fmax, np.max(np.abs(kz * d[:, 2])))
    return {"tau_ms": tau * 1000, "a_cdg_g": round(float(a_cg), 2), "aplast_mm": round(dmax_v * 1000, 2),
            "despl_lateral_mm": round(dmax_h * 1000, 2), "F_taco_N": round(float(Fmax), 1)}


if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    res = {"vertical_10g": [], "horizontal_5g": []}
    for tau in (0.005, 0.010, 0.020, 0.030, 0.050, 0.100):
        res["vertical_10g"].append(simular(2, 10.0, tau))
        res["horizontal_5g"].append(simular(0, 5.0, tau))
    json.dump(res, open("out/choque.json", "w", encoding="utf-8"), indent=1)
    for k, filas in res.items():
        print(k)
        for f_ in filas:
            print(f"  pulso {f_['tau_ms']:5.0f} ms: c.d.g. {f_['a_cdg_g']:5.2f} g, taco aplastado {f_['aplast_mm']:5.2f} mm, "
                  f"desplazamiento lateral {f_['despl_lateral_mm']:5.2f} mm, fuerza en el taco {f_['F_taco_N']:6.1f} N")

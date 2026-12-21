"""Placa base a flexión: compruebo con dos métodos la cuenta a mano del informe (apartado 5.4),
que usa los coeficientes de Timoshenko para placa cuadrada apoyada en los 4 bordes.

1) Serie de Navier (solución exacta de la placa apoyada con carga repartida).
2) Diferencias finitas: resuelvo ∇⁴w = q/D en una malla con w = 0 y ∇²w = 0 en los bordes.
3) Además, la misma placa con carga concentrada donde van las piezas (SDR, potencia y spine board)
   en vez de repartida, que es más realista.

Datos: Al 6061-T6, 250 x 250 x 2 mm, E = 69 GPa, ν = 0,33, carga 1,12 kg a 10 g con FOS 2.
"""
import json
import os

import numpy as np
from scipy.sparse import diags, kron, identity
from scipy.sparse.linalg import spsolve

a, t, E, nu = 0.25, 0.002, 69e9, 0.33
D = E * t ** 3 / (12 * (1 - nu ** 2))
FOS, g = 2.0, 9.81
m_total = 1.12
q0 = FOS * m_total * 10 * g / a ** 2            # Pa


def navier(q, nterm=99):
    """Flecha y momentos en el centro, placa cuadrada apoyada, carga uniforme."""
    w = Mx = 0.0
    x = y = a / 2
    for m in range(1, nterm + 1, 2):
        for n in range(1, nterm + 1, 2):
            qmn = 16 * q / (np.pi ** 2 * m * n)
            k2 = (m * np.pi / a) ** 2 + (n * np.pi / a) ** 2
            wmn = qmn / (D * k2 ** 2)
            s = np.sin(m * np.pi * x / a) * np.sin(n * np.pi * y / a)
            w += wmn * s
            Mx += D * wmn * ((m * np.pi / a) ** 2 + nu * (n * np.pi / a) ** 2) * s
    return w, Mx


def dif_finitas(qmapa, N):
    """Placa apoyada: ∇²M = -q con M = 0 en el borde, y luego ∇²w = -M/D con w = 0 (desdoblando ∇⁴)."""
    h = a / (N + 1)
    T = diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(N, N), dtype=float) / h ** 2
    L = kron(identity(N), T) + kron(T, identity(N))
    Msum = spsolve(L.tocsc(), -qmapa.ravel())
    w = spsolve(L.tocsc(), -Msum / D)
    W = w.reshape(N, N)
    # momentos por diferencias: Mx = -D (w_xx + ν w_yy)
    wxx = (np.roll(W, -1, 1) - 2 * W + np.roll(W, 1, 1)) / h ** 2
    wyy = (np.roll(W, -1, 0) - 2 * W + np.roll(W, 1, 0)) / h ** 2
    Mx = -D * (wxx + nu * wyy); My = -D * (wyy + nu * wxx)
    Mx[[0, -1], :] = Mx[:, [0, -1]] = 0; My[[0, -1], :] = My[:, [0, -1]] = 0
    sig = 6 * np.maximum(abs(Mx), abs(My)) / t ** 2
    return W, sig, h


if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    res = {"q_Pa": q0, "D_Nm": D}
    # mano (Timoshenko)
    res["mano"] = {"w_mm": 0.00406 * q0 * a ** 4 / D * 1e3, "sigma_MPa": 6 * 0.0479 * q0 * a ** 2 / t ** 2 / 1e6}
    # Navier
    w, Mx = navier(q0)
    res["navier"] = {"w_mm": w * 1e3, "sigma_MPa": 6 * Mx / t ** 2 / 1e6}
    # diferencias finitas, carga uniforme, con varias mallas
    res["dif_finitas"] = {}
    for N in (25, 50, 100):
        W, sig, h = dif_finitas(np.full((N, N), q0), N)
        res["dif_finitas"][N] = {"w_mm": float(W.max() * 1e3), "sigma_MPa": float(sig.max() / 1e6)}
    # carga real por piezas (posiciones de la lámina L2A, en mm desde la esquina)
    N = 100
    h = a / (N + 1)
    xs = (np.arange(N) + 1) * h * 1000
    X, Y = np.meshgrid(xs, xs)
    q = np.full((N, N), FOS * 0.34 * 10 * g / a ** 2)                   # peso propio de la placa
    piezas = {"SDR": (20, 20, 110, 70, 0.25), "Potencia": (150, 95, 85, 80, 0.15), "Spine board": (15, 225, 220, 15, 0.38)}
    for nombre, (x0, y0, ancho, fondo, masa) in piezas.items():
        dentro = (X >= x0) & (X <= x0 + ancho) & (Y >= y0) & (Y <= y0 + fondo)
        q[dentro] += FOS * masa * 10 * g / (dentro.sum() * h ** 2)
    W, sig, _ = dif_finitas(q, N)
    res["piezas"] = {"w_mm": float(W.max() * 1e3), "sigma_MPa": float(sig.max() / 1e6)}
    json.dump(res, open("out/placa_base.json", "w", encoding="utf-8"), indent=1)

    print(f"q = {q0:.0f} Pa, D = {D:.2f} N·m")
    print(f"A mano (Timoshenko):       w = {res['mano']['w_mm']:.3f} mm, σ = {res['mano']['sigma_MPa']:.2f} MPa")
    print(f"Serie de Navier:           w = {res['navier']['w_mm']:.3f} mm, σ = {res['navier']['sigma_MPa']:.2f} MPa")
    for N_, v in res["dif_finitas"].items():
        print(f"Dif. finitas {N_:3d}x{N_:<3d}:     w = {v['w_mm']:.3f} mm, σ = {v['sigma_MPa']:.2f} MPa")
    print(f"Carga real por piezas:     w = {res['piezas']['w_mm']:.3f} mm, σ = {res['piezas']['sigma_MPa']:.2f} MPa  (límite 276 MPa)")

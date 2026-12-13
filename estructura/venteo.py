"""Presion dentro de la caja en la subida y la bajada, con 2 agujeros de Ø5 mm.

En el informe (5.6) lo hice a mano cerca del suelo; aqui lo integro en todo el vuelo.
- fuera: atmosfera estandar
- subida a 5 m/s. Bajada colgada del paracaidas, mas rapida arriba porque el aire es menos denso:
  v(z) = 8*sqrt(rho_suelo/rho(z)) m/s
- caudal por el agujero como orificio: Q = Cd*A*sqrt(2*dp/rho)
- dentro gas ideal a T constante: dp/dt = (R*T/V)*dm/dt
Tambien pruebo con la malla (medio agujero tapado), con un solo agujero y con respiraderos
de membrana ePTFE (no dejan pasar agua).
"""
import json
import math
import os

import numpy as np
from scipy.integrate import solve_ivp

R, T, g = 287.05, 250.0, 9.81
V = 0.25 * 0.25 * 0.15 - 0.001  # m^3 de aire dentro
CD = 0.6
A_TAPA = 0.25 * 0.25


def p_std(z):
    if z < 11000:
        return 101325 * (1 - 2.25577e-5 * z) ** 5.25588
    if z < 20000:
        return 22632 * math.exp(-(z - 11000) / 6341.6)
    return 5475 * (1 + (z - 20000) / 216650) ** (-34.163)


def rho_std(z):
    Tz = max(216.65, 288.15 - 0.0065 * z)
    return p_std(z) / (R * Tz)


# Respiradero de membrana ePTFE (GORE PolyVent High Airflow, IP68): 4000 ml/min con 70 mbar.
# En la membrana el flujo es viscoso (Darcy): caudal proporcional a dp. Cojo ese caudal a cualquier presion;
# a baja presion el aire pasa mas facil todavia (deslizamiento en los poros), asi que es conservador.
C_MEMB = 4000e-6 / 60 / 7000  # m^3/s por Pa y por respiradero (High Airflow)
C_PRO = 7600e-6 / 60 / 7000  # High Airflow PRO: 7600 ml/min con 70 mbar


def simular(area, fase, membrana=0, C=C_MEMB):
    z_flot = 27000.0
    if fase == "subida":
        dur = z_flot / 5.0
        vz = lambda t, z: 5.0
        z0 = 0.0
    else:
        dur = 4 * 3600
        vz = lambda t, z: -8.0 * math.sqrt(1.225 / rho_std(max(z, 0.0))) if z > 0 else 0.0
        z0 = z_flot

    def f(t, y):
        z, p_in = y
        p_out = p_std(max(z, 0.0))
        dp = p_in - p_out
        rho = p_in / (R * T)
        if membrana:
            mdot = -membrana * C * rho * dp
        else:
            mdot = -np.sign(dp) * CD * area * math.sqrt(2 * rho * abs(dp))
        return [vz(t, z), R * T / V * mdot]

    stop = lambda t, y: y[0] if fase == "bajada" else 1.0
    stop.terminal = True
    sol = solve_ivp(f, (0, dur), [z0, p_std(z0)], max_step=2.0, events=stop, rtol=1e-8, atol=1e-6)
    z, p_in = sol.y
    dp = p_in - np.array([p_std(max(zz, 0)) for zz in z])
    k = int(np.argmax(np.abs(dp)))
    return {"dp_max_Pa": round(float(abs(dp[k])), 3), "a_altitud_m": round(float(z[k])),
            "F_tapa_N": round(float(abs(dp[k]) * A_TAPA), 4),
            "v_max_m_s": round(max(abs(vz(0, zz)) for zz in z[::50]), 1)}


if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    A1 = math.pi / 4 * 0.005 ** 2
    casos = {"2 agujeros": 2 * A1, "2 agujeros con malla (50 %)": A1, "1 agujero con malla (50 %)": A1 / 2}
    res = {}
    for nombre, A in casos.items():
        res[nombre] = {"subida": simular(A, "subida"), "bajada": simular(A, "bajada")}
    for etiqueta, C in (("High Airflow", C_MEMB), ("High Airflow PRO", C_PRO)):
        for n in (4, 3, 2, 1):
            nombre = f"{n} × membrana {etiqueta}"
            res[nombre] = {"subida": simular(0, "subida", n, C), "bajada": simular(0, "bajada", n, C)}
    json.dump(res, open("out/venteo.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for nombre, r in res.items():
        s, b = r["subida"], r["bajada"]
        print(f"{nombre}: subida Δp máx {s['dp_max_Pa']:.3f} Pa (a {s['a_altitud_m']} m); "
              f"bajada Δp máx {b['dp_max_Pa']:.3f} Pa (a {b['a_altitud_m']} m, caída hasta {b['v_max_m_s']} m/s); "
              f"fuerza en la tapa {max(s['F_tapa_N'], b['F_tapa_N']):.4f} N")

"""Presión dentro de la caja durante la subida y la bajada, con 2 respiraderos de Ø5 mm.

En el informe (5.6) lo saco a mano cerca del suelo. Aquí integro todo el vuelo:
- la presión de fuera sigue la atmósfera estándar con la altitud
- subida a 5 m/s; bajada de la góndola (con la caja dentro) colgada del paracaídas del tren de vuelo,
  que cae más rápido arriba porque el aire es menos denso:
  v(z) = 8 m/s · √(ρ_suelo / ρ(z))
- el aire entra o sale por los agujeros como por un orificio: caudal = Cd·A·√(2·Δp/ρ)
- dentro, gas ideal a temperatura constante: dp/dt = (R·T/V)·(dm/dt)
Pruebo también con la malla tapando la mitad del agujero y con un solo agujero (por si se tapa uno).
"""
import json
import math
import os

import numpy as np
from scipy.integrate import solve_ivp

R, T, g = 287.05, 250.0, 9.81
V = 0.25 * 0.25 * 0.15 - 0.001          # m³ de aire dentro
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


def simular(area, fase):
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
    json.dump(res, open("out/venteo.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for nombre, r in res.items():
        s, b = r["subida"], r["bajada"]
        print(f"{nombre}: subida Δp máx {s['dp_max_Pa']:.3f} Pa (a {s['a_altitud_m']} m); "
              f"bajada Δp máx {b['dp_max_Pa']:.3f} Pa (a {b['a_altitud_m']} m, caída hasta {b['v_max_m_s']} m/s); "
              f"fuerza en la tapa {max(s['F_tapa_N'], b['F_tapa_N']):.4f} N")

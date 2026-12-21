"""Antenas VHF sin tirantes: mástil empotrado en una placa de alimentación atornillada al tablero.

Al principio puse tirantes desde la alimentación hasta las esquinas de arriba de la góndola,
pero cruzan el espacio donde van los otros experimentos. Aquí compruebo que el mástil solo,
empotrado, aguanta las cargas en cualquier dirección y no vibra ni se mueve demasiado.

Modelo:
- antena + mástil + placas: 0,35 kg, con el c.d.g. a 0,17 m por debajo del tablero (conservador:
  meto toda la masa ahí aunque la placa está arriba)
- mástil: tubo de Al 6061 Ø16 x 1,5 mm, empotrado en la placa
- placa de alimentación: 4 tornillos M4 8.8 en un cuadrado de 30 mm, tablero de 12 mm (por confirmar)
- cargas: 10 g vertical (hacia arriba y hacia abajo) + 5 g horizontal en 360°, FOS 2
- golpe: medio seno de 5 g en horizontal (lo que dobla el mástil) de varias duraciones, con la antena
  como 1 grado de libertad y un 2 % de amortiguamiento (metal)
- cable de seguridad corto de la antena a la placa, por si se rompe el mástil
"""
import json
import math
import os

import numpy as np
from scipy.integrate import solve_ivp

g, FOS = 9.81, 2.0
m_total, m_antena = 0.35, 0.20
h = 0.17                                  # m, del tablero al c.d.g.
E, Sy = 69e9, 276e6                       # Al 6061-T6
D_ext, esp = 0.016, 0.0015
I = math.pi / 64 * (D_ext ** 4 - (D_ext - 2 * esp) ** 4)
A_M4, Sy_M4 = 8.78e-6, 640e6
a_torn = 0.015                            # tornillos en (±15, ±15) mm
t_tablero, lado_placa = 0.012, 0.070

if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    peor = {"T_torn": 0, "sigma_mastil": 0}
    for sentido in (-1, 1):                               # 10 g hacia abajo o hacia arriba
        for phi in range(0, 360, 5):
            p = math.radians(phi)
            Fx, Fy = FOS * m_total * 5 * g * math.cos(p), FOS * m_total * 5 * g * math.sin(p)
            Fz = sentido * FOS * m_total * 10 * g        # positivo = tira de la placa hacia abajo (la arranca)
            Mx, My = Fy * h, Fx * h
            tens = []
            for sx in (-1, 1):
                for sy in (-1, 1):
                    # tracción en cada tornillo: parte vertical + parte del momento (F = M·d/Σd²)
                    t = Fz / 4 + (My * sx * a_torn + Mx * sy * a_torn) / (4 * a_torn ** 2)
                    tens.append(t)
            T = max(tens)
            M = math.hypot(Mx, My)
            s = M * (D_ext / 2) / I
            if T > peor["T_torn"]:
                peor.update(T_torn=T, phi_T=phi, sentido_T=sentido)
            if s > peor["sigma_mastil"]:
                peor.update(sigma_mastil=s, M=M)

    k = 3 * E * I / h ** 3
    f = math.sqrt(k / m_antena) / (2 * math.pi)
    flecha = FOS * m_total * 5 * g / k

    # golpe lateral de medio seno sobre la antena (1 gdl): amplificación de la flexión
    wn, z = 2 * math.pi * f, 0.02
    amp = []
    for tau in (0.002, 0.004, 0.006, 0.010, 0.020, 0.050):
        def ab(t):
            return 5 * g * math.sin(math.pi * t / tau) if t <= tau else 0.0
        sol = solve_ivp(lambda t, y: [y[1], -2 * z * wn * y[1] - wn ** 2 * y[0] - ab(t)], (0, tau + 0.1), [0, 0],
                        max_step=tau / 100, rtol=1e-8, atol=1e-12)
        amp.append({"tau_ms": tau * 1000, "amplificacion": round(float(np.max(np.abs(sol.y[0])) * wn ** 2 / (5 * g)), 2)})
    amp_max = max(a["amplificacion"] for a in amp)

    res = {
        "I_mm4": I * 1e12, "M_max_Nm": peor["M"], "sigma_mastil_MPa": peor["sigma_mastil"] / 1e6,
        "SF_mastil": Sy / peor["sigma_mastil"],
        "T_tornillo_max_N": peor["T_torn"], "phi_peor": peor["phi_T"],
        "sigma_M4_MPa": peor["T_torn"] / A_M4 / 1e6, "SF_M4": Sy_M4 * A_M4 / peor["T_torn"],
        "punzonado_tablero_MPa": FOS * m_total * 10 * g / (4 * lado_placa * t_tablero) / 1e6,
        "k_mastil_N_m": k, "f_antena_Hz": f, "flecha_5g_mm": flecha * 1000,
        "golpe": amp, "amplificacion_max": amp_max,
        "sigma_golpe_sin_FOS_MPa": (m_total * 5 * g * amp_max) * h * (D_ext / 2) / I / 1e6,
        "cable_seguridad_N": 2 * FOS * m_antena * 10 * g,   # ×2 por tirón brusco si se rompe el mástil
    }
    json.dump(res, open("out/antena.json", "w", encoding="utf-8"), indent=1)
    print(f"Mástil Ø16x1,5: I = {res['I_mm4']:.0f} mm⁴")
    print(f"Peor momento en la base: {res['M_max_Nm']:.2f} N·m -> σ = {res['sigma_mastil_MPa']:.1f} MPa (SF {res['SF_mastil']:.1f} frente a 276 MPa)")
    print(f"Peor tornillo M4: {res['T_tornillo_max_N']:.0f} N (carga a {res['phi_peor']}°) -> σ = {res['sigma_M4_MPa']:.1f} MPa (SF {res['SF_M4']:.0f})")
    print(f"Punzonado del tablero bajo la placa de 70 mm: {res['punzonado_tablero_MPa']:.3f} MPa")
    print(f"Frecuencia propia de la antena: {res['f_antena_Hz']:.0f} Hz; flecha con 5 g y FOS 2: {res['flecha_5g_mm']:.2f} mm")
    print("Golpe lateral de medio seno de 5 g: " + ", ".join(f"{a['tau_ms']:.0f} ms x{a['amplificacion']}" for a in amp))
    print(f"Con la peor amplificación (x{amp_max}) y sin FOS, el mástil llega a {res['sigma_golpe_sin_FOS_MPa']:.1f} MPa")
    print(f"Cable de seguridad (si se rompe el mástil, tirón x2, FOS 2): {res['cable_seguridad_N']:.0f} N")

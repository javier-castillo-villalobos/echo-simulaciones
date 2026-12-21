"""Humedad dentro de la caja: cuánta agua puede condensar o congelarse y dónde.

Lo que hago:
- Al cerrar la caja en el hangar el aire de dentro lleva vapor. En la subida la caja se enfría
  y ese vapor puede congelarse (escarcha) antes de salir por los respiraderos.
- En la subida el aire SALE de la caja, así que no entra humedad nueva.
- En la bajada el aire ENTRA: la caja se llena otra vez con el aire de cada altura. Ese aire viene
  de capas más templadas y húmedas y la caja sigue fría (τ ≈ 0,95 h y la bajada dura unos 25 min),
  así que el vapor que trae por encima de lo que cabe a la temperatura de la caja se queda como escarcha.
- Caso pesimista: aire SATURADO (HR 100 %, nubes) en toda la columna, y todo el exceso se deposita.
- Al aterrizar, la caja se calienta hasta la temperatura del suelo y la escarcha se funde.

Presión de vapor de saturación: Magnus con los coeficientes de Alduchov y Eskridge (1996),
sobre agua por encima de 0 °C y sobre hielo por debajo.
Atmósfera: la estándar para la presión; temperatura con suelo a +5 °C y −6,5 K/km hasta −56,5 °C.
"""
import json
import math
import os

RA, RV = 287.05, 461.5
g_ = 9.81
V = 0.25 * 0.25 * 0.15 - 0.001          # m³ de aire dentro (igual que venteo.py)
A_AL = 2 * 0.25 * 0.25 + 4 * 0.25 * 0.15  # m² de pared interior de aluminio (la superficie más fría)


def e_sat(Tc):
    """Presión de vapor de saturación en Pa (agua por encima de 0 °C, hielo por debajo)."""
    if Tc >= 0:
        return 610.94 * math.exp(17.625 * Tc / (Tc + 243.04))
    return 611.21 * math.exp(22.587 * Tc / (Tc + 273.86))


def rho_v(Tc, HR=1.0):
    """Vapor en g/m³."""
    return HR * e_sat(Tc) / (RV * (Tc + 273.15)) * 1000


def p_std(z):
    if z < 11000:
        return 101325 * (1 - 2.25577e-5 * z) ** 5.25588
    if z < 20000:
        return 22632 * math.exp(-(z - 11000) / 6341.6)
    return 5475 * (1 + (z - 20000) / 216650) ** (-34.163)


def T_aire(z, T_suelo=5.0):
    return max(-56.5, T_suelo - 0.0065 * z)


def cierre(T_hangar=20.0, HR=0.6, T_caja_min=-32.3):
    """Vapor que hay al cerrar y cuánto puede congelarse en la subida (cota: todo lo que no cabe a T_caja_min)."""
    m0 = rho_v(T_hangar, HR) * V
    cap = rho_v(T_caja_min) * V
    rocio = next(t / 10 for t in range(300, -600, -1) if e_sat(t / 10) <= HR * e_sat(T_hangar))
    return m0, max(0.0, m0 - cap), rocio


def bajada(T_caja, HR=1.0, T_suelo=5.0, z_flot=27000.0, dz=10.0):
    """Recorre la bajada en pasos de presión. El aire que entra se enfría a T_caja; lo que sobra se congela."""
    m_vap = 0.0                                     # a 27 km prácticamente no hay vapor dentro
    dep = 0.0
    entra_total = 0.0
    Tk = T_caja + 273.15
    z = z_flot
    while z > 0:
        z2 = max(0.0, z - dz)
        dp = p_std(z2) - p_std(z)                       # Pa que sube la presión fuera (y dentro)
        dm_aire = V * dp / (RA * Tk)                    # kg de aire que entran
        Ta = T_aire(z2, T_suelo)
        e = HR * e_sat(Ta)
        q = 0.622 * e / (p_std(z2) - 0.378 * e)         # kg de vapor por kg de aire seco (aprox.)
        dv = dm_aire * q * 1000                         # g de vapor que entran
        entra_total += dv
        m_vap += dv
        cap = e_sat(T_caja) / (RV * Tk) * V * 1000      # g que caben en el aire de la caja
        if m_vap > cap:
            dep += m_vap - cap
            m_vap = cap
        z = z2
    return entra_total, dep, m_vap


if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    R = {}
    m0, dep_sub, rocio = cierre()
    R["cierre_hangar"] = {"T_C": 20, "HR": 0.6, "vapor_g": round(m0, 4), "punto_rocio_C": rocio,
                          "escarcha_subida_max_g": round(dep_sub, 4)}
    m0b, dep_subb, rociob = cierre(5.0, 1.0)
    R["cierre_fuera_5C_saturado"] = {"vapor_g": round(m0b, 4), "punto_rocio_C": rociob,
                                     "escarcha_subida_max_g": round(dep_subb, 4)}
    for nombre, Tc in (("nominal", -14.4), ("peor_frio", -32.3), ("extremo", -45.1)):
        ent, dep, queda = bajada(Tc)
        R["bajada_" + nombre] = {"T_caja_C": Tc, "vapor_que_entra_g": round(ent, 4),
                                 "escarcha_g": round(dep, 4), "vapor_en_aire_g": round(queda, 5)}
    peor = max(R["cierre_hangar"]["escarcha_subida_max_g"], R["cierre_fuera_5C_saturado"]["escarcha_subida_max_g"]) \
        + max(R[k]["escarcha_g"] for k in R if k.startswith("bajada"))
    R["agua_total_peor_g"] = round(peor, 3)
    R["pelicula_en_paredes_um"] = round(peor / 1e6 / A_AL * 1e6, 2)            # g -> m³ de agua, / área, en µm
    R["calor_latente_J"] = round(peor * 2834, 0)                              # sublimación ≈ 2834 J/g
    R["efecto_en_T_caja_K"] = round(peor * 2834 / 1557, 2)                    # C de la caja = 1557 J/K
    R["cabe_en_aire_a_5C_g"] = round(rho_v(5.0) * V, 4)
    # Gel de sílice: cojo 0,10 g de agua por g de gel (conservador; a HR alta coge más del 20 %)
    R["gel_silice_necesario_g_x5"] = round(5 * peor / 0.10, 1)
    # Cartucho de gel de sílice entre los respiraderos y la caja: el aire que entra en la bajada lo atraviesa
    # antes de llegar a la caja. Pérdida de carga con Ergun en el peor momento de la bajada (arriba, cayendo rápido).
    z, v = 20000.0, 51.4
    Tz = 216.65
    rho = p_std(z) / (RA * Tz)
    Q = V * g_ * v / (RA * Tz)                       # m³/s: Q = V·(dp/dt)/p con dp/dt = ρ·g·v
    A_c, L_c, d_b, eps, mu = 0.04 * 0.04, 0.02, 0.003, 0.4, 1.42e-5
    u = Q / A_c
    dpL = 150 * mu * (1 - eps) ** 2 * u / (eps ** 3 * d_b ** 2) + 1.75 * rho * (1 - eps) * u ** 2 / (eps ** 3 * d_b)
    R["cartucho"] = {"Q_m3_s": round(Q, 7), "u_m_s": round(u, 4), "dp_Pa": round(dpL * L_c, 2),
                     "gel_g": round(A_c * L_c * 1e6 * 0.7, 1),
                     "vapor_bajada_peor_g": R["bajada_extremo"]["vapor_que_entra_g"]}
    json.dump(R, open("out/humedad.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for k, v in R.items():
        print(k, v)

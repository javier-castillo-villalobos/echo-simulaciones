"""Humedad dentro de la caja: cuanta agua puede acabar condensada o congelada y donde.

- Al cerrar la caja el aire de dentro lleva vapor; en la subida la caja se enfria y puede
  congelarse antes de salir por los respiraderos.
- Subiendo, el aire sale de la caja (no entra humedad nueva).
- Bajando, entra: la caja se vuelve a llenar con aire de cada altura, que viene mas templado y
  humedo mientras la caja sigue fria (tau ~ 0,95 h y la bajada son unos 25 min), y lo que sobra
  se queda como escarcha.
- Caso pesimista: aire saturado (100 %, nubes) en toda la columna y todo el exceso se deposita.
- Al aterrizar la caja se calienta y la escarcha se funde.

Saturacion: Magnus con los coeficientes de Alduchov y Eskridge (1996), sobre agua por encima
de 0 °C y sobre hielo por debajo.
Atmosfera estandar para la presion; T con suelo a +5 °C y -6,5 K/km hasta -56,5 °C.
"""
import json
import math
import os

RA, RV = 287.05, 461.5
g_ = 9.81
V = 0.25 * 0.25 * 0.15 - 0.001  # m^3 de aire dentro (igual que venteo.py)
A_AL = 2 * 0.25 * 0.25 + 4 * 0.25 * 0.15  # m^2 de pared interior de aluminio (la superficie mas fria)


def e_sat(Tc):
    """Presión de vapor de saturación en Pa (agua por encima de 0 °C, hielo por debajo)."""
    if Tc >= 0:
        return 610.94 * math.exp(17.625 * Tc / (Tc + 243.04))
    return 611.21 * math.exp(22.587 * Tc / (Tc + 273.86))


def rho_v(Tc, HR=1.0):
    """Vapor en g/m^3."""
    return HR * e_sat(Tc) / (RV * (Tc + 273.15)) * 1000


def p_std(z):
    if z < 11000:
        return 101325 * (1 - 2.25577e-5 * z) ** 5.25588
    if z < 20000:
        return 22632 * math.exp(-(z - 11000) / 6341.6)
    return 5475 * (1 + (z - 20000) / 216650) ** (-34.163)


def T_aire(z, T_suelo=5.0):
    return max(-56.5, T_suelo - 0.0065 * z)


def cierre(T_hangar=20.0, HR=0.6, T_caja_min=-30.3):
    """Vapor que hay al cerrar y cuánto puede congelarse en la subida (cota: todo lo que no cabe a T_caja_min)."""
    m0 = rho_v(T_hangar, HR) * V
    cap = rho_v(T_caja_min) * V
    rocio = next(t / 10 for t in range(300, -600, -1) if e_sat(t / 10) <= HR * e_sat(T_hangar))
    return m0, max(0.0, m0 - cap), rocio


def bajada(T_caja, HR=1.0, T_suelo=5.0, z_flot=27000.0, dz=10.0):
    """Recorre la bajada en pasos de presión. El aire que entra se enfría a T_caja; lo que sobra se congela."""
    m_vap = rho_v(T_caja) * V * p_std(z_flot) / 101325 * 0  # a 27 km practicamente no hay vapor dentro
    dep = 0.0
    entra_total = 0.0
    Tk = T_caja + 273.15
    z = z_flot
    while z > 0:
        z2 = max(0.0, z - dz)
        dp = p_std(z2) - p_std(z)  # Pa que sube la presion fuera (y dentro)
        dm_aire = V * dp / (RA * Tk)  # kg de aire que entran
        Ta = T_aire(z2, T_suelo)
        e = HR * e_sat(Ta)
        q = 0.622 * e / (p_std(z2) - 0.378 * e)  # kg de vapor por kg de aire seco (aprox.)
        dv = dm_aire * q * 1000  # g de vapor que entran
        entra_total += dv
        m_vap += dv
        cap = e_sat(T_caja) / (RV * Tk) * V * 1000  # g que caben en el aire de la caja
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
    for nombre, Tc in (("nominal", -11.8), ("peor_frio", -30.3), ("extremo", -43.3)):
        ent, dep, queda = bajada(Tc)
        R["bajada_" + nombre] = {"T_caja_C": Tc, "vapor_que_entra_g": round(ent, 4),
                                 "escarcha_g": round(dep, 4), "vapor_en_aire_g": round(queda, 5)}
    total = R["cierre_hangar"]["escarcha_subida_max_g"] + R["bajada_peor_frio"]["escarcha_g"]
    peor = max(R["cierre_hangar"]["escarcha_subida_max_g"], R["cierre_fuera_5C_saturado"]["escarcha_subida_max_g"]) \
        + max(R[k]["escarcha_g"] for k in R if k.startswith("bajada"))
    R["agua_total_peor_g"] = round(peor, 3)
    R["pelicula_en_paredes_um"] = round(peor / 1e6 / A_AL * 1e6, 2)  # g -> m^3 de agua, / area, en um
    R["calor_latente_J"] = round(peor * 2834, 0)  # sublimacion ~ 2834 J/g
    R["efecto_en_T_caja_K"] = round(peor * 2834 / 1557, 2)  # C de la caja = 1557 J/K
    R["cabe_en_aire_a_5C_g"] = round(rho_v(5.0) * V, 4)
    # Gel de silice: cojo 0,10 g de agua por g de gel (conservador; a HR alta coge mas del 20 %)
    R["gel_silice_necesario_g_x5"] = round(5 * peor / 0.10, 1)
    # Cartucho de gel de silice entre los respiraderos y la caja: el aire que entra en la bajada lo atraviesa
    # antes de llegar a la caja. Perdida de carga con Ergun en el peor momento de la bajada (arriba, cayendo rapido).
    z, v = 20000.0, 51.4
    Tz = 216.65
    rho = p_std(z) / (RA * Tz)
    Q = V * g_ * v / (RA * Tz)  # m^3/s: Q = V*(dp/dt)/p con dp/dt = rho*g*v
    A_c, L_c, d_b, eps, mu = 0.04 * 0.04, 0.02, 0.003, 0.4, 1.42e-5
    u = Q / A_c
    dpL = 150 * mu * (1 - eps) ** 2 * u / (eps ** 3 * d_b ** 2) + 1.75 * rho * (1 - eps) * u ** 2 / (eps ** 3 * d_b)
    R["cartucho"] = {"Q_m3_s": round(Q, 7), "u_m_s": round(u, 4), "dp_Pa": round(dpL * L_c, 2),
                     "gel_g": round(A_c * L_c * 1e6 * 0.7, 1),
                     "vapor_bajada_peor_g": R["bajada_extremo"]["vapor_que_entra_g"]}
    json.dump(R, open("out/humedad.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for k, v in R.items():
        print(k, v)

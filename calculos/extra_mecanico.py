"""Comprobaciones que no son el térmico de las placas: dilataciones, espuma,
reparto del calor del CM5 en la pared y gel de sílice.
Uso: python extra_mecanico.py   (escribe out/extra_mecanico.json)
"""
import json
import math
import os

AQUI = os.path.dirname(os.path.abspath(__file__))
R = {}


def r(nombre, valor, dec=3):
    R[nombre] = round(valor, dec)
    print(f"{nombre:40s} {R[nombre]}")


T_mont = 20.0                     # temperatura a la que se monta todo, °C
# Diseño final (XPS 25 mm, 15 en la cara de atrás, pared de atrás de 4 mm):
T_caja_frio = -32.3     # mínima de las placas en el peor caso frío (modelo de nodos, del lado frío)
T_caja_cal = 81.9       # máxima del CM5 en el TVAC caliente al 120 % (CalculiX)
T_xps_frio, T_xps_cal = -59.4, 36.6       # cara de fuera del XPS (extra.py 25)

# 1. Dilatación de la espuma frente a la caja de aluminio
a_al, a_xps, a_fr4, a_inox = 23.6e-6, 70e-6, 16e-6, 16e-6   # 1/K (ASM; ficha URSA 0,07 mm/m·K; FR4 típico)
E_xps, sig_t_xps = 11e6, 100e3                               # Pa (ficha URSA: módulo a tracción ~11 MPa, TR100)
L_ext, L_int = 0.30, 0.25
r("contraccion_XPS_fuera_mm", a_xps * L_ext * (T_mont - T_xps_frio) * 1e3)
r("contraccion_Al_mm", a_al * L_int * (T_mont - T_caja_frio) * 1e3)
# Si la espuma está pegada rígida a la caja, la capa de dentro va a la T de la caja y la de fuera a -60:
eps_pegado = a_xps * (T_mont - T_xps_frio) - a_al * (T_mont - T_caja_frio)
r("tension_XPS_pegada_kPa", E_xps * eps_pegado / 1e3, 1)
r("FOS_XPS_pegada", sig_t_xps / (E_xps * eps_pegado), 2)
# Suelta (solo encintada): la tensión sale solo de la diferencia entre la capa de fuera y la de dentro
eps_suelta = a_xps * (T_caja_frio - T_xps_frio)
r("tension_XPS_suelta_kPa", E_xps * eps_suelta / 1e3, 1)
r("FOS_XPS_suelta", sig_t_xps / (E_xps * eps_suelta), 2)
r("margen_XPS_frio_C", T_xps_frio - (-50.0), 1)        # negativo = por debajo de lo que garantiza la ficha
r("margen_XPS_caliente_C", 75.0 - T_xps_cal, 1)

# 2. Spine board (FR4, 220 mm entre tornillos) atornillada a la pared de aluminio
L_sb = 0.220
holgura = (3.4 - 3.0) / 2 * 1e-3            # agujero de paso M3 de 3,4 mm
for nom, T in (("frio", T_caja_frio), ("caliente", T_caja_cal)):
    r(f"desplaz_spine_{nom}_mm", abs(a_al - a_fr4) * L_sb * abs(T - T_mont) * 1e3)
r("holgura_M3_mm", holgura * 1e3, 2)
r("desplaz_SDR_caliente_mm", abs(a_al - a_fr4) * 0.110 * (T_caja_cal - T_mont) * 1e3)

# 3. Espuma de la base: si apoyara toda la caja en el aterrizaje (no lo hace, va sobre los tacos)
m, g, FOS = 3.3, 9.81, 2.0
p = FOS * m * 10 * g / (L_ext ** 2)
r("presion_XPS_base_kPa", p / 1e3, 2)
r("FOS_compresion_XPS", 300e3 / p * FOS, 1)

# 4. CM5 en la pared de 1 mm: resistencia de reparto (aleta radial) desde la huella del CM5
k_al = 167.0
r1 = math.sqrt(0.055 * 0.040 / math.pi)          # radio equivalente de la huella 55 × 40
r2 = 0.125                                       # media pared
for t_mm in (1, 4, 6):
    Rs = math.log(r2 / r1) / (2 * math.pi * k_al * t_mm * 1e-3)
    r(f"R_reparto_pared_{t_mm}mm_K_W", Rs, 2)
    r(f"dT_reparto_{t_mm}mm_TVAC_120_K", Rs * 9.0 * 1.2, 1)

# 5. Gel de sílice: capacidad frente al agua que puede entrar
m_gel = 22 + 10                                  # cartucho + bolsa, g
cap = 0.05                                       # capacidad útil prudente, 5 % de su masa (frío, baja HR)
agua = 0.10                                      # g, peor caso (humedad.py)
r("capacidad_gel_g", m_gel * cap, 2)
r("FOS_gel", m_gel * cap / agua, 1)

os.makedirs(os.path.join(AQUI, "out"), exist_ok=True)
json.dump(R, open(os.path.join(AQUI, "out", "extra_mecanico.json"), "w", encoding="utf-8"), indent=1)

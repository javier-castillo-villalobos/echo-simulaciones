"""Cuentas a mano de ECHO pasadas a Python (para no liarme con la calculadora).
Masas, cargas de 10 g / 5 g, tornillos, tacos, separadores, placa base, tablero, spine board,
tapa, venteo, frecuencia propia, antenas, parte electrica y termico en permanente.
Al lado de cada dato pongo de donde sale.

python cargas.py -> lo saca por pantalla y lo guarda en out/cargas.json
"""
import json
import math
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "termico"))
from echo_termico import h_conv, SIGMA, K0

g = 9.81
FOS = 2.0  # factor de seguridad propio sobre las cargas del manual (BEXUS no fija uno para estudiantes)
R = {}  # resultados


def r(clave, valor, nd=3):
    R[clave] = round(valor, nd)
    return valor


# 1. masas
# Selection Workshop: CM5 0,30, SDR 0,25, GNSS+antena 0,10, potencia 0,15, arnes 0,15, conectores RF 0,10
# Hoja C1: paredes+tapa Al 0,57, placa base 0,34, XPS (se calcula abajo), varios 0,07
m_elec_caja = 0.30 + 0.25 + 0.10 + 0.15 + 0.10 + 0.10 + 0.08  # arnes interior 0,10 de 0,15; spine board + SSD 0,08 (estimado)
T_XPS = 0.030  # espesor de XPS (al principio 40 mm)
EXT = (0.25 + 2 * T_XPS, 0.15 + 2 * T_XPS)  # exterior en planta y en alto
m_xps = (EXT[0] ** 2 * EXT[1] - 0.25 * 0.25 * 0.15) * 33
r("m_xps", m_xps)
m_estr_caja = 0.57 + 0.34 + m_xps + 0.05 + 0.07  # + tornilleria de la caja 0,05
m_caja = r("m_caja_kg", m_elec_caja + m_estr_caja)
m_d = r("m_diseno_kg", math.ceil(m_caja * 1.2 * 10) / 10)  # +20 % y redondeo hacia arriba
r("m_elec_caja", m_elec_caja); r("m_estr_caja", m_estr_caja)

# 2. CARGAS (BEXUS UM: 10 g vertical, 5 g horizontal)
Fv = r("Fv_N", m_d * 10 * g)
Fh = r("Fh_N", m_d * 5 * g)

# Geometria de anclaje: 4 tornillos M6 en las esquinas de la placa base, a 8 mm de cada pared
s = r("s_m", 0.250 - 2 * 0.008)  # separacion entre tornillos
h_taco = 0.020  # taco de goma Ø25x20
z_cg = r("z_cg_m", h_taco + EXT[1] / 2)  # c.d.g. en el centro geometrico de la caja con XPS (conservador)
M = r("M_vuelco_Nm", Fh * z_cg)
F_mom_x = r("F_mom_eje_N", M / (2 * s))  # carga segun un lado: 4 tornillos a +-s/2
F_mom_diag = r("F_mom_diag_N", M / (s * math.sqrt(2)))  # carga en diagonal: sum d^2 = s^2, d_max = s/sqrt2 (peor)
F_v_torn = r("F_v_tornillo_N", Fv / 4)
T_max = r("T_tornillo_N", F_v_torn + F_mom_diag)  # 10 g hacia arriba (conservador) + vuelco
C_max = r("C_taco_N", F_v_torn + F_mom_diag)  # 10 g hacia abajo + vuelco (compresion en el taco)
V_torn = r("V_tornillo_N", Fh / 4)

# Tornillo M6 inox A2-70 (ISO 3506-1): As = 20,1 mm^2, Rp0,2 = 450 MPa, Rm = 700 MPa
As6 = 20.1e-6
r("sigma_M6_MPa", FOS * T_max / As6 / 1e6, 2)
r("MS_M6_traccion", 450e6 * As6 / (FOS * T_max) - 1, 1)
r("tau_M6_MPa", FOS * V_torn / As6 / 1e6, 2)

# Taco de goma Ø25x20 (silicona, ~50 ShA): A = pi*12,5^2 mm^2; G ~ 0,6 MPa; E ~ 3G
A_t = math.pi * 0.0125 ** 2
r("A_taco_mm2", A_t * 1e6, 1)
r("sigma_taco_MPa", FOS * C_max / A_t / 1e6)
r("tau_taco_MPa", FOS * V_torn / A_t / 1e6)
Gr = 0.6e6
gam = FOS * V_torn / A_t / Gr
r("gamma_taco", gam); r("desplaz_lateral_mm", gam * h_taco * 1000, 2)
S_forma = 0.0125 / (2 * h_taco)  # factor de forma = area cargada / area libre lateral
Ec = 3 * Gr * (1 + 2 * 0.5 * S_forma ** 2)  # modulo a compresion corregido (k ~ 0,5 para ~50 ShA)
k_taco = Ec * A_t / h_taco
r("S_forma", S_forma); r("Ec_MPa", Ec / 1e6); r("k_taco_kN_m", k_taco / 1e3, 1)
f_n = r("f_propia_Hz", 1 / (2 * math.pi) * math.sqrt(4 * k_taco / m_d), 1)
r("flecha_estatica_1g_mm", m_d * g / (4 * k_taco) * 1000, 3)

# Separador del XPS (tubo Ø10/6 del largo del espesor de XPS): G10 frente a aluminio
A_sep = math.pi / 4 * (0.010 ** 2 - 0.006 ** 2)
r("A_sep_mm2", A_sep * 1e6, 1)
Fpre = 1000.0  # precarga limitada (par bajo por la goma), N
r("sigma_sep_MPa", (Fpre + FOS * C_max) / A_sep / 1e6, 1)
r("G_sep_G10_WK", 0.30 * A_sep / T_XPS, 5)  # k G10 ~ 0,30 W/mK
r("G_sep_Al_WK", 167 * A_sep / T_XPS, 4)  # k 6061 ~ 167 W/mK
# Camino termico por anclaje: separador G10 + taco de silicona (k ~ 0,2) en serie
G_goma = 0.20 * A_t / h_taco
G_anc_1 = 1 / (1 / (0.30 * A_sep / T_XPS) + 1 / G_goma)
r("G_goma_WK", G_goma, 5); r("G_anclajes_4_WK", 4 * G_anc_1, 4)
# Tornillo pasante (opcion fail-safe): acero inox M6 (k 16) por el tablero (k 0,13) -> lo limita el tablero
G_torn = 16 * 28.3e-6 / 0.080
r("G_tornillo_inox_WK", G_torn, 5)

# Placa base Al 6061-T6 2 mm: arranque del borde y aplastamiento en el agujero
t_pb, d0, e1 = 0.002, 0.0064, 0.008
r("arranque_N", 2 * (e1 - d0 / 2) * t_pb * 207e6, 0)  # tauu 6061-T6 ~ 207 MPa
# Aplastamiento segun EN 1999-1-1 tabla 8.5: F_b = k1*alfab*fu*d*t / gammaM2 (tiene en cuenta que e1 es corto)
alfa_b = min(e1 / (3 * d0), 700 / 310, 1.0)
r("alfa_b", alfa_b, 3)
r("aplastamiento_N", 2.5 * alfa_b * 310e6 * 0.006 * t_pb / 1.25, 0)  # k1 = 2,5 (e2 grande), gammaM2 = 1,25
# El desgarro y el aplastamiento son fallos en el plano de la chapa: los produce el cortante (FOS*V = 73,6 N),
# no la traccion. La traccion (FOS*T = 258 N) intenta arrancar la chapa a traves de la arandela (Ø12, ISO 7089).
r("F_plano_N", 2 * 147.15 / 4, 1)
r("tau_arranque_arandela_MPa", 2 * 129.2 / (math.pi * 0.012 * t_pb) / 1e6, 2)
r("e1_min_mm", 1.2 * d0 * 1000, 2)  # EN 1999-1-1: e1 >= 1,2*d0
# Flexion de la placa base (placa cuadrada apoyada en los bordes por las paredes): Timoshenko alfa=0,00406, beta=0,0479
m_sobre_placa = 0.25 + 0.15 + 0.38 + 0.34  # SDR, potencia, spine board con CM5/SSD/GNSS, la propia placa
q = FOS * m_sobre_placa * 10 * g / 0.25 ** 2
D = 69e9 * t_pb ** 3 / (12 * (1 - 0.33 ** 2))
r("q_placa_Pa", q, 0); r("D_placa_Nm", D, 2)
r("w_placa_mm", 0.00406 * q * 0.25 ** 4 / D * 1000, 2)
r("sigma_placa_MPa", 6 * 0.0479 * q * 0.25 ** 2 / t_pb ** 2 / 1e6, 1)

# Tablero de contrachapado (espesor (sin confirmar) con SSC; supongo 12 mm) con arandela M6x30
t_tab, d_ar = 0.012, 0.030
r("punzonado_tablero_MPa", FOS * T_max / (math.pi * d_ar * t_tab) / 1e6, 3)  # admisible ~2 MPa (cortadura rodante)
r("compresion_tablero_MPa", FOS * C_max / (math.pi / 4 * (d_ar ** 2 - d0 ** 2)) / 1e6, 3)  # admisible ~6 MPa perp. fibra

# Spine board (FR4 1,6 mm, ~220x130 mm) con CM5 + GNSS/IMU + SSD: 4 separadores M3 a la pared + 2 escuadras a la base
m_spine = 0.38
r("F_spine_5g_N", m_spine * 5 * g)
r("F_sep_M3_N", FOS * m_spine * 10 * g / 6)  # 10 g repartidos en 6 puntos
D_fr4 = 22e9 * 0.0016 ** 3 / (12 * (1 - 0.15 ** 2))
mpa = m_spine / (0.22 * 0.13)
r("f_spine_Hz", math.pi / 2 * (1 / 0.22 ** 2 + 1 / 0.13 ** 2) * math.sqrt(D_fr4 / mpa), 0)
# SDR con 4 tornillos M3 (As 5,03 mm^2)
r("sigma_M3_SDR_MPa", FOS * 0.25 * 10 * g / 4 / 5.03e-6 / 1e6, 2)
# Tapa (Al 1 mm, 0,17 kg) + XPS de arriba (0,14 kg) con 8 tornillos M3, 10 g hacia arriba
r("F_M3_tapa_N", FOS * (0.17 + 0.14) * 10 * g / 8)

# Venteo: 2 agujeros Ø5. Caudal = V/p, dp/dt ; dp/dt = rho*g*v
V_int = 0.25 * 0.25 * 0.15 - 0.0010  # menos ~1 L de componentes
A_v = 2 * math.pi / 4 * 0.005 ** 2
for nombre, rho, v in (("ascenso_suelo", 1.225, 5.0), ("descenso_suelo", 1.225, 8.0)):
    dpdt = rho * g * v
    Q = V_int / 101325 * dpdt
    vel = Q / A_v
    dp = 0.5 * rho * (vel / 0.6) ** 2  # Cd = 0,6
    r(f"dpdt_{nombre}_Pa_s", dpdt, 1); r(f"dp_{nombre}_Pa", dp, 4)
r("F_tapa_sellada_kN", 101325 * 0.25 ** 2 / 1000, 2)  # lo que empujaria la tapa sin venteo

# 3. antenas
m_ant = 0.20 + 0.15  # antena + mastil/soporte (WS: VHF 0,40 kg las dos; soportes 0,30)
# Sin tirantes (cruzarian el espacio de los otros experimentos): mastil empotrado en la placa de alimentacion
M_mast = FOS * m_ant * 5 * g * 0.17  # 5 g horizontal con el c.d.g. a 0,17 m
I_t = math.pi / 64 * (0.016 ** 4 - 0.013 ** 4)
r("M_mastil_Nm", M_mast, 2); r("I_tubo_mm4", I_t * 1e12, 0)
r("sigma_mastil_MPa", M_mast * 0.008 / I_t / 1e6, 1)
# 4 tornillos M4 en (+-15, +-15) mm: vertical + momento en diagonal (F = M*d/sum d^2, d = 15*sqrt2 mm, sum d^2 = 4*d^2... en diagonal 2 a d y 2 a 0)
Fz_ant = FOS * m_ant * 10 * g
d_diag = 0.015 * math.sqrt(2)
r("T_M4_vertical_N", Fz_ant / 4, 1)
r("T_M4_momento_N", M_mast * d_diag / (2 * d_diag ** 2), 1)
r("T_M4_total_N", Fz_ant / 4 + M_mast * d_diag / (2 * d_diag ** 2), 1)
k_m = 3 * 69e9 * I_t / 0.17 ** 3
r("k_mastil_kN_m", k_m / 1e3, 1)
r("f_antena_Hz", math.sqrt(k_m / 0.20) / (2 * math.pi), 0)
r("flecha_antena_mm", FOS * m_ant * 5 * g / k_m * 1000, 2)
r("cable_seguridad_N", 2 * FOS * 0.20 * 10 * g, 0)  # tiron x2 si se rompe el mastil
r("hueco_crash_pad_mm", 400 - 340)

# 4. electrico
cargas = {"CM5": 9.0, "LibreSDR": 4.0, "GNSS": 0.5, "IMU": 0.1}
P_cargas = sum(cargas.values())
eta = 0.85
P_in = P_cargas / eta
P_A = P_in + 3.2
r("P_cargas_W", P_cargas); r("P_in_W", P_in); r("P_perdidas_W", P_in - P_cargas); r("P_A_W", P_A)
for V in (24.0, 28.8, 32.0):
    r(f"I_A_{V}V", P_A / V); r(f"P_R_{V}V", V * V / 270, 2)
r("P_B_W", P_A + 28.8 ** 2 / 270, 2)
r("dV_cable_V", P_A / 24.0 * 2 * 1.0 * 0.0529, 3)  # AWG22, 1 m ida + 1 m vuelta, 52,9 m ohm/m
for h in (4.0, 5.4, 10.0):
    r(f"E_A_{h}h_Wh", P_A * h, 1); r(f"bat_A_{h}h_pct", P_A * h / 374 * 100, 1)
    r(f"E_B_{h}h_Wh", (P_A + 28.8 ** 2 / 270) * h, 1)

# 5. termico a mano
k = 0.034
Ai = 2 * 0.25 * 0.25 + 4 * 0.25 * 0.15
Ae = 2 * EXT[0] ** 2 + 4 * EXT[0] * EXT[1]
Am = (Ai + Ae) / 2
G_xps = k * Am / T_XPS
r("Ai", Ai, 4); r("Ae", Ae, 4); r("Am", Am, 4); r("G_xps", G_xps)
tg, p, P = -57.0, 5.0, 16 * 0.8  # aire gondola caso frio, 5 hPa, 80 % de potencia
Ts = -50.0  # superficie supuesta, se itera
for _ in range(30):
    hc = h_conv(Ts, tg, p, 0.5, EXT[0])
    hr = 4 * 0.9 * SIGMA * ((Ts + tg) / 2 + K0) ** 3
    G_sup = (hc + hr) * Ae
    G_tot = 1 / (1 / G_xps + 1 / G_sup) + 0.15
    Tc = tg + P / G_tot
    Ts = tg + (P - 0.15 * (Tc - tg)) / G_sup
r("hc", hc, 4); r("hr", hr); r("G_sup", G_sup); r("G_tot", G_tot); r("T_caja_mano", Tc, 1); r("T_sup", Ts, 1)
C_tot = 0.85 * 900 + (0.25 + 0.30 + 0.15) * 800 + 0.5 * m_xps * 1300
r("C_tot_JK", C_tot, 0); r("tau_h", C_tot / G_tot / 3600, 2)
r("hr_TVAC_30", 4 * 0.9 * SIGMA * (40 + K0) ** 3, 2)
# TVAC caliente a mano: +30 °C, 10 mbar, potencia al 120 % (19,2 W), anclajes y cables que conducen poco (0,04 W/K)
P_tv, ta = 16 * 1.2, 30.0
Ts = 45.0
for _ in range(30):
    hc_t = h_conv(Ts, ta, 10.0, 0.2, EXT[0])
    hr_t = 4 * 0.9 * SIGMA * ((Ts + ta) / 2 + K0) ** 3
    G_sup_t = (hc_t + hr_t) * Ae
    G_t = 1 / (1 / G_xps + 1 / G_sup_t) + 0.04
    Tc_t = ta + P_tv / G_t
    Ts = ta + (P_tv - 0.04 * (Tc_t - ta)) / G_sup_t
r("hc_TVAC", hc_t, 3); r("hr_TVAC", hr_t, 2); r("G_sup_TVAC", G_sup_t); r("G_tot_TVAC", G_t); r("T_caja_TVAC", Tc_t, 1)
r("T_OBC_TVAC", Tc_t + 9 * 1.2 / 5.0, 1)  # el CM5 esta 9*1,2/5 °C por encima de la caja (pad de 5 W/K)

os.makedirs("out", exist_ok=True)
json.dump(R, open("out/cargas.json", "w", encoding="utf-8"), indent=1)
for kk, vv in R.items():
    print(f"{kk:28s} {vv}")

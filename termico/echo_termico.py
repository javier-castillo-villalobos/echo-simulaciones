"""
ECHO (BEXUS 18) - modelo térmico transitorio de nodos concentrados
==================================================================

Para qué: ver si la caja de ECHO puede volar solo con control térmico PASIVO
(espuma + caminos de conducción + acabado), o si hace falta calefactor.

Cómo: unos pocos nodos (placas, caja de aluminio, capas de espuma), cada uno con
su capacidad térmica C = m·cp, unidos por conductancias G. La capa exterior de la
espuma intercambia calor con el aire de la góndola por convección y radiación.
Las propiedades del aire se calculan con la presión y la temperatura, así que la
convección cae como tiene que caer cuando el globo sube.

Ecuación de cada nodo i:   C_i · dT_i/dt = P_i − Σ_j G_ij (T_i − T_j) − Q_ext,i

Entorno (BEXUS User Manual v8.3, apdo. 5.5):
  - Fig. 5-14, datos de vuelo de BEXUS 19: aire dentro de la góndola ≈ −45 °C en
    flotación, aire exterior ≈ −60 °C, presión en flotación 5-25 hPa.
  - Ensayo TVAC de ZARM: puntos obligatorios +30 °C / 1000 mbar y −50 °C / 10 mbar.

Uso:  python echo_termico.py      (casos, barridos y gráficas en ./out)
Los valores marcados "POR CONFIRMAR" hay que sustituirlos por los de las fichas / CAD.
"""
import json
import math
import os
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.integrate import solve_ivp

SIGMA = 5.670e-8   # W/m²K⁴, Stefan-Boltzmann
R_AIRE = 287.05    # J/kg·K
G0 = 9.81          # m/s²
K0 = 273.15


# --------------------------------------------------------------------------
# PARÁMETROS
# --------------------------------------------------------------------------
@dataclass
class Componente:
    nombre: str
    masa: float      # kg
    cp: float        # J/kg·K
    potencia: float  # W disipados encendido
    g_cond: float    # W/K, unión a la caja (pad térmico o separadores)
    area: float      # m², área que ve el interior de la caja (radiación/convección)
    t_min: float     # °C, mínima de funcionamiento
    t_max: float     # °C, máxima de funcionamiento


@dataclass
class Diseno:
    # Caja de aluminio (paredes + tapa + placa base), medidas interiores
    caja_x: float = 0.25
    caja_y: float = 0.25
    caja_z: float = 0.15
    caja_masa: float = 0.85         # kg (hoja C1 da 0,91; se usa 0,85 por quedar del lado frío)
    caja_cp: float = 900.0          # J/kg·K, aluminio
    # Espuma XPS
    esp_t: float = 0.025            # m (al principio 40 mm, luego 30; 25 tras la comprobación en 3D)
    esp_k: float = 0.034            # W/m·K (URSA XPS, 20-60 mm)
    esp_rho: float = 33.0           # kg/m³ POR CONFIRMAR
    esp_cp: float = 1300.0          # J/kg·K
    esp_capas: int = 10             # nodos en el espesor de la espuma (con 10 ya no cambia; ver convergencia.py)
    # Superficie exterior
    eps_ext: float = 0.90           # espuma desnuda ≈ 0,9; cinta de aluminio ≈ 0,1
    alfa_ext: float = 0.30          # absortividad solar (solo si hay sol)
    # Anclaje a la góndola (se salta la espuma)
    g_anclaje: float = 0.10         # W/K, 4 tacos de goma; cálculo a mano 0,03 -> 0,10 conservador
    # Cables que atraviesan la espuma
    g_cables: float = 0.05          # W/K; cálculo a mano 0,01-0,02 -> 0,05 conservador
    eps_int: float = 0.80           # emisividad interior (placas y pared)
    componentes: list = field(default_factory=lambda: [
        # Potencias del Selection Workshop: CM5 9 W, LibreSDR 4 W,
        # pérdidas DC/DC 2,4 W + GNSS 0,5 W + IMU 0,1 W = 3,0 W  ->  16 W disipados
        #           nombre    masa  cp   P    G    área   Tmin   Tmax
        Componente("SDR",      0.25, 800, 4.0, 7.5, 0.020,   0.0, 70.0),   # LibreSDR comercial (supuesto)
        Componente("OBC",      0.30, 800, 9.0, 5.0, 0.020, -20.0, 85.0),   # CM5 estándar
        Componente("PWR+GNSS", 0.15, 800, 3.0, 2.0, 0.010, -40.0, 85.0),
    ])


@dataclass
class Escenario:
    nombre: str
    t_lab: float = 20.0          # °C, sala de integración
    t_rampa: float = 0.0         # °C, rampa de lanzamiento (manual: 0 a −15 °C)
    t_trop: float = -60.0        # °C, aire exterior en la tropopausa
    t_flot_ext: float = -58.0    # °C, aire exterior en flotación
    desfase_gondola: float = 13.0  # K, aire de la góndola más caliente que fuera (BX19 ≈ 13 K)
    p_flot: float = 10.0         # hPa
    z_flot: float = 27000.0      # m
    v_ascenso: float = 5.0       # m/s
    t_on: float = -1.0           # h, encendido (respecto al lanzamiento)
    t_fin_flot: float = 4.0      # h, corte
    descenso_h: float = 0.4      # h
    t_suelo_despues: float = -10.0  # °C, zona de aterrizaje
    t_fin: float = 5.5           # h, fin de la simulación
    escala_pot: float = 1.0      # multiplica todas las potencias
    sol_wm2: float = 0.0         # W/m² que llegan a la caja (dentro de la góndola ≈ 0)
    v_interior: float = 0.5      # m/s, aire alrededor de la caja
    t_inicio: float = -4.0       # h


# --------------------------------------------------------------------------
# ENTORNO
# --------------------------------------------------------------------------
def presion_std_hpa(z):
    """Atmósfera estándar EE. UU. (hPa) hasta 32 km."""
    if z < 11000:
        return 1013.25 * (1 - 2.25577e-5 * z) ** 5.25588
    if z < 20000:
        return 226.32 * math.exp(-(z - 11000) / 6341.6)
    return 54.75 * (1 + (z - 20000) / 216650) ** (-34.163)


def altitud(t_h, sc):
    if t_h <= 0:
        return 0.0
    t_asc = sc.z_flot / sc.v_ascenso / 3600
    if t_h <= t_asc:
        return sc.v_ascenso * 3600 * t_h
    if t_h <= sc.t_fin_flot:
        return sc.z_flot
    if t_h <= sc.t_fin_flot + sc.descenso_h:
        f = (t_h - sc.t_fin_flot) / sc.descenso_h
        return sc.z_flot * (1 - f) ** 0.6      # cae rápido al principio, más lento cerca del suelo
    return 0.0


def t_aire_ext(z, sc, t_suelo):
    """Perfil a tramos con la forma de los sondeos PTU de la fig. 5-13 del manual."""
    z_trop = 10000.0
    if z <= z_trop:
        return t_suelo + (sc.t_trop - t_suelo) * z / z_trop
    if z <= 20000:
        return sc.t_trop
    return sc.t_trop + (sc.t_flot_ext - sc.t_trop) * min(1.0, (z - 20000) / max(1.0, sc.z_flot - 20000))


def entorno(t_h, sc):
    """Devuelve (T aire góndola °C, presión hPa, velocidad aire m/s, T sumidero radiativo °C)."""
    if t_h < -3.5:
        return sc.t_lab, 1013.25, 0.2, sc.t_lab
    z = altitud(t_h, sc)
    if t_h <= 0:
        # en la rampa: el aire de la góndola pasa de T lab a T rampa (BX19: ~1,5 h)
        tg = sc.t_rampa + (sc.t_lab - sc.t_rampa) * math.exp(-(t_h + 3.5) / 0.5)
        return tg, 1013.25, sc.v_interior, tg
    aterrizado = t_h > sc.t_fin_flot + sc.descenso_h
    t_suelo = sc.t_suelo_despues if aterrizado else sc.t_rampa
    t_ext = t_aire_ext(z, sc, t_suelo)
    tg = t_ext + sc.desfase_gondola * (z / sc.z_flot if z > 0 else 0.0)
    if aterrizado:
        tg = sc.t_suelo_despues
    p = sc.p_flot if z >= sc.z_flot - 1 else max(presion_std_hpa(z), sc.p_flot)
    v = sc.v_interior + (1.0 if 0 < t_h < sc.z_flot / sc.v_ascenso / 3600 else 0.0)
    return tg, p, v, tg


# --------------------------------------------------------------------------
# TRANSMISIÓN DE CALOR
# --------------------------------------------------------------------------
def prop_aire(t_c, p_hpa):
    T = t_c + K0
    rho = p_hpa * 100 / (R_AIRE * T)                 # gas ideal
    mu = 1.458e-6 * T ** 1.5 / (T + 110.4)           # Sutherland
    k = 0.0241 * (T / 273.15) ** 0.81
    return rho, mu, k, 0.71


def h_conv(t_sup, t_aire, p_hpa, v, L):
    """Convección natural (Churchill-Chu) + forzada (placa plana laminar), combinadas."""
    tf = 0.5 * (t_sup + t_aire)
    rho, mu, k, pr = prop_aire(tf, p_hpa)
    beta = 1.0 / (tf + K0)
    dT = abs(t_sup - t_aire) + 1e-6
    ra = G0 * beta * dT * L ** 3 * rho ** 2 / mu ** 2 * pr
    nu_n = 0.68 + 0.670 * ra ** 0.25 / (1 + (0.492 / pr) ** (9 / 16)) ** (4 / 9)
    h_n = nu_n * k / L
    re = rho * max(v, 1e-6) * L / mu
    h_f = 0.664 * re ** 0.5 * pr ** (1 / 3) * k / L
    return (h_n ** 3 + h_f ** 3) ** (1 / 3)


# --------------------------------------------------------------------------
# MODELO
# --------------------------------------------------------------------------
class Modelo:
    def __init__(self, d, sc):
        self.d, self.sc = d, sc
        self.nc = len(d.componentes)
        x, y, z = d.caja_x, d.caja_y, d.caja_z
        n = d.esp_capas if d.esp_t > 0 else 0
        self.nf = n
        self.C_esp, self.G_esp = [], []
        t = d.esp_t
        if n:
            dx = t / n
            for i in range(n):
                r_in, r_out = i * dx, (i + 1) * dx
                a_in = 2 * ((x + 2*r_in) * (y + 2*r_in) + (x + 2*r_in) * (z + 2*r_in) + (y + 2*r_in) * (z + 2*r_in))
                a_out = 2 * ((x + 2*r_out) * (y + 2*r_out) + (x + 2*r_out) * (z + 2*r_out) + (y + 2*r_out) * (z + 2*r_out))
                vol = (x + 2*r_out) * (y + 2*r_out) * (z + 2*r_out) - (x + 2*r_in) * (y + 2*r_in) * (z + 2*r_in)
                self.C_esp.append(vol * d.esp_rho * d.esp_cp)
                self.G_esp.append(d.esp_k * 0.5 * (a_in + a_out) / dx)    # G = k·A_media/L
        self.a_ext = 2 * ((x + 2*t) * (y + 2*t) + (x + 2*t) * (z + 2*t) + (y + 2*t) * (z + 2*t))
        self.L_ext = max(x, y, z) + 2 * t
        self.N = self.nc + 1 + self.nf
        self.entorno_fijo = None    # (T aire, p hPa, v, T sumidero) para la cámara TVAC
        self.siempre_on = False

    def potencias(self, t_h):
        on = self.siempre_on or (self.sc.t_on <= t_h <= self.sc.t_fin_flot + self.sc.descenso_h + 0.5)
        return [c.potencia * self.sc.escala_pot if on else 0.0 for c in self.d.componentes]

    def derivadas(self, t_s, T):
        t_h = t_s / 3600.0
        d, sc = self.d, self.sc
        tg, p, v, tsum = self.entorno_fijo if self.entorno_fijo is not None else entorno(t_h, sc)
        dT = np.zeros_like(T)
        ib = self.nc                      # índice del nodo caja
        Cb = d.caja_masa * d.caja_cp
        P = self.potencias(t_h)
        # placas <-> caja: conducción (pad) + convección interior + radiación
        for i, c in enumerate(d.componentes):
            h_in = h_conv(T[i], T[ib], p, 0.05, 0.1)
            q_rad = d.eps_int * SIGMA * c.area * ((T[i] + K0) ** 4 - (T[ib] + K0) ** 4)
            q = c.g_cond * (T[i] - T[ib]) + h_in * c.area * (T[i] - T[ib]) + q_rad
            dT[i] += (P[i] - q) / (c.masa * c.cp)
            dT[ib] += q / Cb
        # caja -> anclajes y cables (puentean la espuma) -> aire de la góndola
        dT[ib] -= (d.g_anclaje + d.g_cables) * (T[ib] - tg) / Cb
        # cadena de capas de espuma
        if self.nf:
            pri = ib + 1
            g01 = 2 * self.G_esp[0]       # de la caja al centro de la 1.ª capa (medio espesor)
            q = g01 * (T[ib] - T[pri])
            dT[ib] -= q / Cb
            dT[pri] += q / self.C_esp[0]
            for j in range(self.nf - 1):
                a, b = pri + j, pri + j + 1
                q = self.G_esp[j] * (T[a] - T[b])
                dT[a] -= q / self.C_esp[j]
                dT[b] += q / self.C_esp[j + 1]
            ext = pri + self.nf - 1
            C_ext = self.C_esp[-1]
        else:
            ext, C_ext = ib, Cb
        t_sup = T[ext]
        h = h_conv(t_sup, tg, p, v, self.L_ext)
        q_conv = h * self.a_ext * (t_sup - tg)
        q_rad = d.eps_ext * SIGMA * self.a_ext * ((t_sup + K0) ** 4 - (tsum + K0) ** 4)
        q_sol = d.alfa_ext * sc.sol_wm2 * self.a_ext / 6.0     # una cara al sol
        dT[ext] += (q_sol - q_conv - q_rad) / C_ext
        return dT

    def simular(self):
        sc = self.sc
        T0 = np.full(self.N, sc.t_lab, dtype=float)
        ts = np.arange(sc.t_inicio, sc.t_fin, 1 / 60) * 3600
        sol = solve_ivp(self.derivadas, (ts[0], ts[-1]), T0, t_eval=ts, method="LSODA", max_step=60)
        return sol.t / 3600, sol.y

    def estacionario(self, t_amb, p_hpa, v=0.2, escala_pot=None):
        """Régimen estacionario en cámara a t_amb / p_hpa, todo encendido, sin sol (puntos TVAC)."""
        sc = replace(self.sc, sol_wm2=0.0, escala_pot=self.sc.escala_pot if escala_pot is None else escala_pot)
        m = Modelo(self.d, sc)
        m.entorno_fijo = (t_amb, p_hpa, v, t_amb)
        m.siempre_on = True
        sol = solve_ivp(m.derivadas, (0, 60 * 3600), np.full(m.N, t_amb, dtype=float), method="LSODA", max_step=900)
        return sol.y[:, -1]


# --------------------------------------------------------------------------
# CASOS
# --------------------------------------------------------------------------
NOMINAL = Escenario("Nominal (tipo BEXUS 19)")
FRIO = Escenario("Peor caso frío", t_rampa=-15.0, t_trop=-70.0, t_flot_ext=-65.0, desfase_gondola=8.0,
                 p_flot=5.0, escala_pot=0.8, t_fin_flot=5.5, t_fin=7.0, t_suelo_despues=-15.0)
EXTREMO = replace(FRIO, nombre="Extremo (−80 °C)", t_trop=-80.0, t_flot_ext=-80.0)
CALIENTE = Escenario("Caliente en flotación", t_rampa=5.0, t_trop=-50.0, t_flot_ext=-45.0, desfase_gondola=15.0,
                     p_flot=25.0, escala_pot=1.2, sol_wm2=150.0)

PUNTOS_TVAC = [("+30 °C / 1000 mbar", 30.0, 1000.0), ("+30 °C / 10 mbar", 30.0, 10.0),
               ("−50 °C / 10 mbar", -50.0, 10.0), ("−60 °C / 10 mbar", -60.0, 10.0)]

# Anclajes y cables: a mano salen 0,03 y 0,006 W/K, pero no lo sé seguro hasta medirlo.
# En cada caso uso el valor que lo pone peor: en frío, que conduzcan mucho (se escapa más calor);
# en caliente, que conduzcan poco (se queda más calor dentro).
G_FRIO = dict(g_anclaje=0.10, g_cables=0.05)
G_CALOR = dict(g_anclaje=0.03, g_cables=0.01)


def para_frio(d):
    return replace(d, **G_FRIO)


def para_calor(d):
    return replace(d, **G_CALOR)


def resumen(d, sc):
    m = Modelo(d, sc)
    t, Y = m.simular()
    on = (t >= sc.t_on) & (t <= sc.t_fin_flot + sc.descenso_h)
    res = {c.nombre: {"min": float(Y[i][on].min()), "max": float(Y[i][on].max())} for i, c in enumerate(d.componentes)}
    res["caja_min"] = float(Y[m.nc][on].min())
    return t, Y, m, res


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs("out", exist_ok=True)
    base = Diseno()
    salida = {"casos": {}, "tvac": {}, "barrido": {}, "sensibilidad": {}, "calefactor": []}

    # 1) Historias de temperatura del diseño final (XPS 25 mm)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), sharey=True)
    for ax, sc in zip(axes, [NOMINAL, FRIO, CALIENTE]):
        t, Y, m, res = resumen(para_calor(base) if sc is CALIENTE else para_frio(base), sc)
        salida["casos"][sc.nombre] = res
        ax.plot(t, [entorno(x, sc)[0] for x in t], color="0.6", ls="--", label="Aire góndola")
        for i, c in enumerate(base.componentes):
            ax.plot(t, Y[i], label=c.nombre)
        ax.plot(t, Y[m.nc], color="k", lw=1, label="Caja Al")
        ax.axhline(0, color="tab:blue", lw=0.6, ls=":")
        ax.axvspan(sc.t_on, sc.t_fin_flot + sc.descenso_h, color="0.95")
        ax.set_title(sc.nombre); ax.set_xlabel("Horas desde el lanzamiento"); ax.grid(alpha=0.3)
    axes[0].set_ylabel("Temperatura (°C)"); axes[0].legend(fontsize=8, loc="lower left")
    fig.suptitle("Diseño final: XPS 25 mm, pads térmicos, tacos de goma, espuma desnuda (ε = 0,9), sin calefactor")
    fig.tight_layout(); fig.savefig("out/historias_base.png", dpi=150); plt.close(fig)

    # 2) Puntos TVAC (sin sol, potencia nominal y +20 %)
    for lab, ta, pa in PUNTOS_TVAC:
        for esc in (1.0, 1.2):
            T = Modelo(para_calor(base) if ta > 0 else para_frio(base), NOMINAL).estacionario(ta, pa, escala_pot=esc)
            salida["tvac"][f"{lab} x{esc}"] = {c.nombre: round(float(T[i]), 1) for i, c in enumerate(base.componentes)}

    # 3) Barrido de espesor de espuma y acabado exterior
    espesores = [0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    for eps, lab in [(0.9, "espuma desnuda ε=0,9"), (0.1, "cinta Al ε=0,1")]:
        fria, cal, tv = [], [], []
        for th in espesores:
            d = replace(base, esp_t=th, eps_ext=eps)
            _, _, _, rf = resumen(para_frio(d), FRIO)
            _, _, _, rc = resumen(para_calor(d), CALIENTE)
            fria.append(min(rf[c.nombre]["min"] for c in d.componentes))
            cal.append(max(rc[c.nombre]["max"] for c in d.componentes))
            T = Modelo(para_calor(d), NOMINAL).estacionario(30.0, 10.0, escala_pot=1.2)
            tv.append(float(max(T[:len(d.componentes)])))
        mm = [x * 1000 for x in espesores]
        salida["barrido"][lab] = {"mm": mm, "frio_min": fria, "caliente_max": cal, "tvac30_10mbar_120": tv}
        ax[0].plot(mm, fria, marker="o", label=lab)
        ax[1].plot(mm, cal, marker="o", label=f"Flotación caliente, {lab}")
        ax[1].plot(mm, tv, marker="s", ls="--", label=f"TVAC +30 °C/10 mbar +20 %, {lab}")
    ax[0].axhline(0, color="r", lw=1); ax[0].text(1, 1.5, "comercial (0 °C)", color="r", fontsize=8)
    ax[0].axhline(-40, color="purple", lw=1); ax[0].text(1, -38.5, "industrial (−40 °C)", color="purple", fontsize=8)
    ax[1].axhline(70, color="r", lw=1); ax[1].text(1, 71, "LibreSDR 70 °C (supuesto)", color="r", fontsize=8)
    ax[1].axhline(85, color="purple", lw=1); ax[1].text(1, 86, "industrial / CM5 85 °C", color="purple", fontsize=8)
    for a, ttl in zip(ax, ["Peor caso frío: placa más fría (°C)", "Casos calientes: placa más caliente (°C)"]):
        a.set_xlabel("Espesor de XPS (mm)"); a.set_title(ttl); a.grid(alpha=0.3); a.legend(fontsize=7)
    fig.tight_layout(); fig.savefig("out/barrido_espuma.png", dpi=150); plt.close(fig)

    # 4) Sensibilidad a pads y anclajes
    variantes = {
        "Base": None,
        "Sin pads térmicos (solo separadores, 0,2 W/K)": replace(base, componentes=[replace(c, g_cond=0.2) for c in base.componentes]),
        "Anclajes metálicos sin goma (4 W/K)": replace(base, g_anclaje=4.0),
        "Anclajes 0,3 W/K": replace(base, g_anclaje=0.3),
    }
    for k, d in variantes.items():
        # en las variantes de anclajes el valor es el que pongo; en el resto, el peor de cada caso
        if d is None:
            df, dc = para_frio(base), para_calor(base)
        elif "nclajes" in k:
            df = dc = d
        else:
            df, dc = para_frio(d), para_calor(d)
        _, _, _, rf = resumen(df, FRIO)
        _, _, _, rc = resumen(dc, CALIENTE)
        T = Modelo(dc, NOMINAL).estacionario(30.0, 10.0, escala_pot=1.2)
        salida["sensibilidad"][k] = {"frio_min": round(min(rf[c.nombre]["min"] for c in df.componentes), 1),
                                     "caliente_max": round(max(rc[c.nombre]["max"] for c in df.componentes), 1),
                                     "tvac30_10mbar_120": round(float(max(T[:len(dc.componentes)])), 1)}

    # 5) Conductancia efectiva y calefactor necesario (estacionario, aire de góndola del caso frío)
    tg_frio = FRIO.t_flot_ext + FRIO.desfase_gondola
    p_frio = sum(c.potencia for c in base.componentes) * FRIO.escala_pot
    for th in espesores:
        d = replace(base, esp_t=th)
        m = Modelo(d, FRIO)
        T = m.estacionario(tg_frio, FRIO.p_flot, v=FRIO.v_interior, escala_pot=FRIO.escala_pot)
        g_ef = p_frio / (T[m.nc] - tg_frio)
        fila = {"mm": th * 1000, "G_ef": g_ef, "T_caja": float(T[m.nc])}
        for objetivo in (10.0, 0.0, -20.0):
            fila[f"P_calef_{int(objetivo)}C"] = max(0.0, g_ef * (objetivo - tg_frio) - p_frio)
        salida["calefactor"].append(fila)

    with open("out/resultados.json", "w", encoding="utf-8") as f:
        json.dump(salida, f, indent=1, ensure_ascii=False)
    print(json.dumps({k: salida[k] for k in ("casos", "tvac", "sensibilidad")}, indent=1, ensure_ascii=False))
    print(json.dumps(salida["calefactor"], indent=1))

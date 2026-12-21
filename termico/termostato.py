"""Opción C: calefactor con termostato solo para la SDR, por si la LibreSDR se queda comercial (0 a 70 °C).

Simulo un calefactor de P_max pegado a la SDR que se enciende cuando la SDR baja de T_on.
Para que el integrador no sufra con un interruptor brusco, el termostato es "suave": entre
T_on y T_on + 2 °C la potencia pasa de P_max a 0 (en la realidad un bimetálico tiene una
histéresis de 2-5 °C, así que el consumo medio es parecido).

Salida: temperatura de la SDR al encender, mínima en vuelo (del despegue al aterrizaje),
energía del calefactor y tiempo equivalente a plena potencia, para varias potencias.
"""
import json
import os

import numpy as np
from scipy.integrate import solve_ivp
from echo_termico import Diseno, Componente, FRIO, NOMINAL, EXTREMO, Modelo, replace, entorno


class ModeloTermostato(Modelo):
    def __init__(self, d, sc, p_max, t_on=2.0, banda=2.0):
        d = replace(d, componentes=list(d.componentes) + [Componente("Calefactor", 0.01, 900, 0.0, 10.0, 0.001, -100, 200)])
        super().__init__(d, sc)
        self.p_max, self.t_on, self.banda = p_max, t_on, banda
        self.i_cal = len(d.componentes) - 1

    def p_calef(self, T_sdr, t_h):
        if not (self.sc.t_on <= t_h <= self.sc.t_fin_flot + self.sc.descenso_h + 0.5):
            return 0.0
        f = np.clip((self.t_on + self.banda - T_sdr) / self.banda, 0.0, 1.0)
        return self.p_max * f

    def derivadas(self, t_s, T):
        dT = super().derivadas(t_s, T)
        P = self.p_calef(T[0], t_s / 3600)
        dT[self.i_cal] += P / (0.01 * 900)
        return dT


def correr(p_max, sc):
    m = ModeloTermostato(Diseno(), sc, p_max)
    ts = np.arange(sc.t_inicio, sc.t_fin, 1 / 60) * 3600
    sol = solve_ivp(m.derivadas, (ts[0], ts[-1]), np.full(m.N, sc.t_lab), t_eval=ts, method="LSODA", max_step=30)
    t = sol.t / 3600
    vuelo = (t >= 0) & (t <= sc.t_fin_flot + sc.descenso_h)          # desde el despegue hasta el aterrizaje
    k_on = int(np.argmin(abs(t - sc.t_on)))
    P = np.array([m.p_calef(sol.y[0][k], t[k]) for k in range(len(t))])
    E = float(np.trapezoid(P, t))
    return {"P_max": p_max, "SDR_al_encender": round(float(sol.y[0][k_on]), 1),
            "SDR_min_vuelo": round(float(sol.y[0][vuelo].min()), 1),
            "h_bajo_0_vuelo": round(float((sol.y[0][vuelo] < 0).sum() / 60), 2),
            "energia_Wh": round(E, 1), "horas_encendido_equiv": round(E / p_max, 2) if p_max else 0.0}


if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    res = {}
    for sc in (NOMINAL, FRIO, EXTREMO):
        res[sc.nombre] = [correr(p, sc) for p in (0.0, 5.0, 10.0, 15.0, 20.0, 25.0)]
    json.dump(res, open("out/termostato.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for k, filas in res.items():
        print(k)
        for f in filas:
            print(f"  P = {f['P_max']:4.1f} W -> SDR al encender {f['SDR_al_encender']:5.1f} °C, mín en vuelo {f['SDR_min_vuelo']:6.1f} °C, "
                  f"{f['h_bajo_0_vuelo']:4.2f} h bajo 0 °C, "
                  f"calefactor {f['energia_Wh']:5.1f} Wh ({f['horas_encendido_equiv']:.2f} h a tope)")

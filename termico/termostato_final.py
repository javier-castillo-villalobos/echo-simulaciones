"""Opción para tener más margen en frío: un calefactor pequeño con termostato que SOLO se enciende
cuando la SDR baja de T_on. En el TVAC caliente está apagado, así que no suma calor.
Diseño final: XPS 25 mm, anclajes del lado frío (0,10 + 0,05 W/K), 80 % de potencia.
Uso: python termostato_final.py
"""
import json
import os

import numpy as np
from scipy.integrate import solve_ivp
from echo_termico import Diseno, FRIO, EXTREMO, NOMINAL, para_frio
from termostato import ModeloTermostato

T_ON = -25.0          # °C: se enciende por debajo de -25 y está a tope por debajo de -27 (banda de 2 °C)


def correr(p_max, sc, esp=0.025):
    d = para_frio(Diseno(esp_t=esp))
    m = ModeloTermostato(d, sc, p_max, t_on=T_ON - 2.0)
    ts = np.arange(sc.t_inicio, sc.t_fin, 1 / 60) * 3600
    sol = solve_ivp(m.derivadas, (ts[0], ts[-1]), np.full(m.N, sc.t_lab), t_eval=ts, method="LSODA", max_step=30)
    t = sol.t / 3600
    vuelo = (t >= 0) & (t <= sc.t_fin_flot + sc.descenso_h)
    P = np.array([m.p_calef(sol.y[0][k], t[k]) for k in range(len(t))])
    E = float(np.trapezoid(P, t))
    nombres = [c.nombre for c in d.componentes][:3]
    return {"P_max": p_max, "min_vuelo": {n: round(float(sol.y[i][vuelo].min()), 1) for i, n in enumerate(nombres)},
            "energia_Wh": round(E, 1), "horas_a_tope": round(E / p_max, 2) if p_max else 0.0}


if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    res = {}
    for sc in (NOMINAL, FRIO, EXTREMO):
        res[sc.nombre] = [correr(p, sc) for p in (0.0, 3.0, 5.0)]
        for f in res[sc.nombre]:
            print(f"{sc.nombre:28s} P = {f['P_max']:.0f} W  mín {f['min_vuelo']}  {f['energia_Wh']} Wh")
    json.dump(res, open("out/termostato_final.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)

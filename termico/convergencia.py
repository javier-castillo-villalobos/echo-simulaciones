"""Comprobación numérica del modelo térmico.

1) Capas de espuma: con 10 capas (las del modelo), ¿cambia algo si pongo 2, 5, 20 o 40?
2) Paso de tiempo: con 60 s de paso máximo, ¿cambia algo con 15 o 240 s?
3) Balance de energía: en régimen permanente, lo que entra (potencia) tiene que ser igual a lo
   que sale por la superficie, los anclajes y los cables.
Si el resultado casi no cambia, el número que doy no depende de cómo he montado el modelo.
"""
import json
import os

import numpy as np
from scipy.integrate import solve_ivp
from echo_termico import (Diseno, FRIO, NOMINAL, Modelo, replace, resumen, h_conv, SIGMA, K0)


def minimo_frio(d, max_step=60):
    m = Modelo(d, FRIO)
    ts = np.arange(FRIO.t_inicio, FRIO.t_fin, 1 / 60) * 3600
    sol = solve_ivp(m.derivadas, (ts[0], ts[-1]), np.full(m.N, FRIO.t_lab), t_eval=ts, method="LSODA", max_step=max_step)
    t = sol.t / 3600
    on = (t >= FRIO.t_on) & (t <= FRIO.t_fin_flot + FRIO.descenso_h)
    return float(min(sol.y[0][on].min(), sol.y[1][on].min()))


if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    res = {"capas": {}, "paso": {}}
    for n in (2, 5, 10, 20, 40):
        d = replace(Diseno(), esp_capas=n)
        T = Modelo(d, NOMINAL).estacionario(30.0, 10.0, escala_pot=1.2)
        res["capas"][n] = {"frio_min": round(minimo_frio(d), 2), "tvac_max": round(float(max(T[0], T[1])), 2)}
    for paso in (15, 30, 60, 120, 240):
        res["paso"][paso] = round(minimo_frio(Diseno(), max_step=paso), 2)

    # balance de energía en estacionario (peor caso frío, aire de la góndola a -57 °C, 5 hPa)
    d = Diseno()
    m = Modelo(d, FRIO)
    tg, p = FRIO.t_flot_ext + FRIO.desfase_gondola, FRIO.p_flot
    T = m.estacionario(tg, p, v=FRIO.v_interior, escala_pot=FRIO.escala_pot)
    P = sum(c.potencia for c in d.componentes) * FRIO.escala_pot
    ib, ext = m.nc, m.N - 1
    q_puentes = (d.g_anclaje + d.g_cables) * (T[ib] - tg)
    q_conv = h_conv(T[ext], tg, p, FRIO.v_interior, m.L_ext) * m.a_ext * (T[ext] - tg)
    q_rad = d.eps_ext * SIGMA * m.a_ext * ((T[ext] + K0) ** 4 - (tg + K0) ** 4)
    res["balance"] = {"P_W": P, "puentes_W": round(q_puentes, 3), "conv_W": round(q_conv, 3), "rad_W": round(q_rad, 3),
                      "suma_W": round(q_puentes + q_conv + q_rad, 3),
                      "error_pct": round(100 * (q_puentes + q_conv + q_rad - P) / P, 3)}
    json.dump(res, open("out/convergencia.json", "w", encoding="utf-8"), indent=1)

    print("Capas de espuma -> mínima en frío / máxima en TVAC (°C)")
    for n, v in res["capas"].items():
        print(f"  {n:3d} capas: {v['frio_min']:7.2f} / {v['tvac_max']:6.2f}")
    print("Paso máximo -> mínima en frío (°C)")
    for k, v in res["paso"].items():
        print(f"  {k:4d} s: {v:7.2f}")
    b = res["balance"]
    print(f"Balance: entra {b['P_W']:.2f} W; sale {b['puentes_W']:.2f} (anclajes y cables) + {b['conv_W']:.2f} (convección) "
          f"+ {b['rad_W']:.2f} (radiación) = {b['suma_W']:.2f} W -> error {b['error_pct']:.3f} %")

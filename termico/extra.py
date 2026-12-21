"""Casos térmicos que faltaban, para asegurarme de que el diseño aguanta también fuera del vuelo previsto.

1) Pruebas en el laboratorio: la caja cerrada y encendida en una sala a 20 °C (y a 30 °C) a presión normal.
2) Vuelo largo: flotación hasta 9 h en el peor caso frío (el manual da vuelos de 2 a 5 h, pero puede alargarse).
3) Espera larga en la rampa sin encender: la caja 6 h a −15 °C antes de encender (arranque en frío).
4) Temperatura de la cara de fuera del XPS (la espuma tiene un rango de uso).
5) Salto de temperatura entre cada placa y la caja.
"""
import json
import os
import sys
from dataclasses import replace

import numpy as np

from echo_termico import Diseno, Modelo, FRIO, NOMINAL, para_frio, para_calor, resumen


ESP = float(sys.argv[1]) / 1000 if len(sys.argv) > 1 else 0.025   # espesor de XPS en mm (25, diseño final, por defecto)
if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    R = {}
    base = Diseno(esp_t=ESP)
    nombres = [c.nombre for c in base.componentes]

    # 1) laboratorio a 1 atm
    for T_sala in (20.0, 30.0):
        for esc in (1.0, 1.2):
            T = Modelo(para_calor(base), NOMINAL).estacionario(T_sala, 1013.25, v=0.2, escala_pot=esc)
            R[f"lab_{T_sala:.0f}C_{int(esc * 100)}"] = {n: round(float(T[i]), 1) for i, n in enumerate(nombres)} | {"caja": round(float(T[3]), 1)}

    # 2) vuelo largo en frío
    for horas in (5.5, 7.0, 9.0):
        sc = replace(FRIO, t_fin_flot=horas, t_fin=horas + 1.5)
        t, Y, m, res = resumen(para_frio(base), sc)
        R[f"frio_flotacion_hasta_{horas}h"] = {n: round(res[n]["min"], 1) for n in nombres}

    # 3) espera larga en la rampa sin encender. En echo_termico la rampa empieza siempre a −3,5 h;
    #    aquí cambio solo el entorno antes del lanzamiento para que la caja salga de la sala a −7 h.
    import echo_termico as et
    entorno_orig = et.entorno

    def entorno_rampa_larga(t_h, sc):
        if t_h < -7.0:
            return sc.t_lab, 1013.25, 0.2, sc.t_lab
        if t_h <= 0:
            tg = sc.t_rampa + (sc.t_lab - sc.t_rampa) * np.exp(-(t_h + 7.0) / 0.5)
            return tg, 1013.25, sc.v_interior, tg
        return entorno_orig(t_h, sc)

    et.entorno = entorno_rampa_larga
    sc = replace(FRIO, t_inicio=-7.5)
    t, Y = Modelo(para_frio(base), sc).simular()
    et.entorno = entorno_orig
    k_on = int(np.argmin(abs(t - sc.t_on)))
    R["arranque_tras_6h_en_rampa"] = {n: round(float(Y[i, k_on]), 1) for i, n in enumerate(nombres)}
    R["min_vuelo_tras_6h_en_rampa"] = {n: round(float(Y[i, t >= 0].min()), 1) for i, n in enumerate(nombres)}
    t2, Y2 = Modelo(para_frio(base), FRIO).simular()
    k2 = int(np.argmin(abs(t2 - FRIO.t_on)))
    R["arranque_normal_frio"] = {n: round(float(Y2[i, k2]), 1) for i, n in enumerate(nombres)}

    # 4) cara de fuera del XPS: mínimo en frío y máximo en caliente/TVAC
    m = Modelo(para_frio(base), FRIO)
    t, Y = m.simular()
    R["xps_cara_fuera_min_frio"] = round(float(Y[-1].min()), 1)
    Tt = Modelo(para_calor(base), NOMINAL).estacionario(30.0, 10.0, v=0.2, escala_pot=1.2)
    R["xps_cara_fuera_tvac"] = round(float(Tt[-1]), 1)
    R["caja_tvac"] = round(float(Tt[3]), 1)

    # 5) salto placa - caja en el TVAC caliente (lo que más aprieta)
    R["salto_placa_caja_tvac"] = {n: round(float(Tt[i] - Tt[3]), 2) for i, n in enumerate(nombres)}

    json.dump(R, open("out/extra_%dmm.json" % round(ESP * 1000), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for k, v in R.items():
        print(k, v)

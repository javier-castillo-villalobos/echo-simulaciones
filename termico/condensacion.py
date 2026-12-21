"""Dónde condensa el vapor dentro de la caja en cada fase del vuelo, y cuánto hay que esperar al recuperarla.

Idea: el vapor condensa (o se congela) en la superficie más fría. Con el modelo térmico de echo_termico.py
miro en cada instante si alguna placa está más fría que la pared de aluminio.
- Hay escarcha en la pared desde que la pared baja del punto de rocío del aire con el que se cerró la caja
  (20 °C y 60 % -> 11,9 °C). A partir de ahí la supongo siempre presente (lado seguro).
- Con escarcha en la pared, el aire de dentro está saturado a la temperatura de la pared, así que una placa
  más fría que la pared recoge agua. Margen = T placa − T pared: si es negativo, hay riesgo.
Casos:
  1) electrónica encendida hasta 30 min después de aterrizar (lo previsto),
  2) electrónica apagada al cortar el globo (antes de la bajada),
y para cada uno el peor caso frío y el nominal.
Después: la caja recuperada se lleva a una sala a 20 °C y 50 % (punto de rocío 9,3 °C). Calculo cuánto
tarda todo lo de dentro en pasar de 9,3 + 2 °C, que es cuando ya se puede abrir sin que condense.
"""
import json
import math
import os
from dataclasses import replace

import numpy as np
from scipy.integrate import solve_ivp

from echo_termico import Diseno, Modelo, NOMINAL, FRIO, para_frio
from humedad import e_sat

ROCIO_CIERRE = 11.9       # °C, de humedad.py (20 °C, 60 %)
T_SALA, HR_SALA = 20.0, 0.5


def rocio(T, HR):
    e = HR * e_sat(T)
    lo, hi = -80.0, T
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if e_sat(mid) < e else (lo, mid)
    return 0.5 * (lo + hi)


class ModeloApagado(Modelo):
    """Igual que el modelo, pero la electrónica se apaga a la hora t_off."""
    def __init__(self, d, sc, t_off):
        super().__init__(d, sc)
        self.t_off = t_off

    def potencias(self, t_h):
        on = self.sc.t_on <= t_h <= self.t_off
        return [c.potencia * self.sc.escala_pot if on else 0.0 for c in self.d.componentes]


def fases(sc):
    t_asc = sc.z_flot / sc.v_ascenso / 3600
    return [("rampa, apagada", sc.t_inicio + 0.5, sc.t_on), ("encendido en rampa", sc.t_on, 0.0),
            ("subida", 0.0, t_asc), ("flotación", t_asc, sc.t_fin_flot),
            ("bajada", sc.t_fin_flot, sc.t_fin_flot + sc.descenso_h),
            ("después de aterrizar", sc.t_fin_flot + sc.descenso_h, sc.t_fin)]


def analizar(d, sc, apagar_al_cortar):
    t_off = sc.t_fin_flot if apagar_al_cortar else sc.t_fin_flot + sc.descenso_h + 0.5
    m = ModeloApagado(d, sc, t_off)
    t, Y = m.simular()
    pared = Y[m.nc]
    placas = Y[:m.nc]
    margen = placas.min(axis=0) - pared
    hay_escarcha = np.maximum.accumulate(pared < ROCIO_CIERRE)
    res = {}
    for nombre, a, b in fases(sc):
        k = (t >= a) & (t < b)
        if not k.any():
            continue
        mk = margen[k]
        riesgo = bool(((mk < 0) & hay_escarcha[k]).any())
        res[nombre] = {"margen_min_K": round(float(mk.min()), 2), "pared_min_C": round(float(pared[k].min()), 1),
                       "escarcha_en_pared": bool(hay_escarcha[k].any()), "riesgo_en_placas": riesgo}
    return t, Y, m, res


def recuperar(d, Y_final, m, horas=8.0):
    """La caja, apagada, pasa del suelo a la sala. Devuelve el tiempo hasta que todo supera el rocío + 2 K."""
    m2 = Modelo(d, m.sc)
    m2.entorno_fijo = (T_SALA, 1013.25, 0.2, T_SALA)
    m2.siempre_on = False
    m2.potencias = lambda t_h: [0.0] * m2.nc
    ts = np.arange(0, horas * 3600 + 1, 60)
    sol = solve_ivp(m2.derivadas, (0, ts[-1]), Y_final, t_eval=ts, method="LSODA", max_step=60)
    t = sol.t / 3600
    dentro = sol.y[:m2.nc + 1]                       # placas y pared
    td = rocio(T_SALA, HR_SALA)
    ok = dentro.min(axis=0) > td + 2.0
    t_ok = float(t[np.argmax(ok)]) if ok.any() else float("nan")
    margen = sol.y[:m2.nc].min(axis=0) - sol.y[m2.nc]
    placas_mas_frias_h = float((margen < 0).sum() / 60.0)
    return {"rocio_sala_C": round(td, 1), "horas_hasta_abrir": round(t_ok, 2),
            "horas_placas_mas_frias_que_pared": round(placas_mas_frias_h, 2),
            "margen_min_K": round(float(margen.min()), 2)}


if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    d = para_frio(Diseno())
    salida = {}
    for sc in (NOMINAL, FRIO):
        for apagar in (False, True):
            clave = f"{sc.nombre} | {'apagada al cortar' if apagar else 'encendida hasta aterrizar'}"
            t, Y, m, res = analizar(d, sc, apagar)
            # se recupera 2 h después de aterrizar (estado de la caja en ese momento)
            t_rec = sc.t_fin_flot + sc.descenso_h + 2.0
            i = int(np.argmin(abs(t - min(t_rec, t[-1]))))
            res["recuperación (2 h después de aterrizar)"] = recuperar(d, Y[:, i], m)
            res["temperaturas al recuperar"] = {"pared_C": round(float(Y[m.nc, i]), 1),
                                                "placa_mas_fria_C": round(float(Y[:m.nc, i].min()), 1)}
            salida[clave] = res
            print("\n" + clave)
            for f, r in res.items():
                print(f"  {f:40s} {r}")
    json.dump(salida, open("out/condensacion.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)

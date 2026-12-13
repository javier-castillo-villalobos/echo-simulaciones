"""Caso A contra caso B:
  A: sin resistencia, solo calienta la electronica
  B: A + una HS25 de 270 ohm fija a la bateria (28,8^2/270 = 3,07 W)
Para el frio uso los anclajes que mas conducen y para el calor los que menos (ver echo_termico.py).
Guarda out/casos_ab.json y out/historias_ab.png
"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from echo_termico import *

ESCENARIOS = [NOMINAL, FRIO, EXTREMO, CALIENTE]
PLACAS = ("SDR", "OBC")
A = Diseno()


def con_resistencia(d, P=28.8 ** 2 / 270):
    return replace(d, componentes=list(d.componentes) + [Componente("Resistencia", 0.03, 900, P, 5.0, 0.002, -100, 200)])


B = con_resistencia(A)


def historia(d, sc):
    m = Modelo(d, sc)
    t, Y = m.simular()
    idx = [i for i, c in enumerate(d.componentes) if c.nombre in PLACAS]
    return t, np.min([Y[i] for i in idx], axis=0), np.max([Y[i] for i in idx], axis=0), Y[m.nc]


def estudio(d, envolvente=True):
    """envolvente=True: frío con G_FRIO y caliente con G_CALOR. False: los anclajes que traiga d."""
    df, dc = (para_frio(d), para_calor(d)) if envolvente else (d, d)
    out = {}
    for sc in ESCENARIOS:
        t, tmin, _, caja = historia(df, sc)
        _, _, tmax, _ = historia(dc, sc)
        on = (t >= sc.t_on) & (t <= sc.t_fin_flot + sc.descenso_h)
        dt = 1 / 60
        out[sc.nombre] = dict(min=float(tmin[on].min()), max=float(tmax[on].max()), caja_min=float(caja[on].min()),
                              h_bajo_m40=float((tmin[on] < -40).sum() * dt), h_bajo_m20=float((tmin[on] < -20).sum() * dt),
                              h_bajo_0=float((tmin[on] < 0).sum() * dt),
                              t=t.tolist(), T=tmin.tolist(), env=[entorno(x, sc)[0] for x in t])
    tv = {}
    idx = [i for i, c in enumerate(d.componentes) if c.nombre in PLACAS]
    for lab, ta, pa in PUNTOS_TVAC:
        for esc in (1.0, 1.2):
            # en los puntos calientes interesa la placa mas caliente; en los frios, la mas fria
            T = Modelo(dc if ta > 0 else df, NOMINAL).estacionario(ta, pa, escala_pot=esc)
            tv[f"{lab} x{esc}"] = float(max(T[i] for i in idx)) if ta > 0 else float(min(T[i] for i in idx))
    out["tvac"] = tv
    return out


if __name__ == "__main__":
    os.makedirs("out", exist_ok=True)
    RA, RB = estudio(A), estudio(B)
    sens = []
    for V in (24.0, 28.8, 32.0):
        r = estudio(con_resistencia(A, V * V / 270))
        sens.append((f"B con batería a {V} V ({V*V/270:.2f} W)", r[FRIO.nombre]["min"], r[EXTREMO.nombre]["min"],
                     r[CALIENTE.nombre]["max"], r["tvac"]["+30 °C / 10 mbar x1.2"]))
    for lab, mod in [("XPS 20 mm", dict(esp_t=0.02)), ("XPS 40 mm", dict(esp_t=0.04)), ("XPS 60 mm", dict(esp_t=0.06))]:
        for nom, d in (("A", replace(A, **mod)), ("B", con_resistencia(replace(A, **mod)))):
            r = estudio(d)
            sens.append((f"{lab}, caso {nom}", r[FRIO.nombre]["min"], r[EXTREMO.nombre]["min"],
                         r[CALIENTE.nombre]["max"], r["tvac"]["+30 °C / 10 mbar x1.2"]))
    for lab, ga in [("Anclajes 0,30 W/K", 0.30), ("Anclajes metálicos 4 W/K", 4.0)]:
        r = estudio(replace(A, g_anclaje=ga, g_cables=0.05), envolvente=False)
        sens.append((f"{lab}, caso A", r[FRIO.nombre]["min"], r[EXTREMO.nombre]["min"],
                     r[CALIENTE.nombre]["max"], r["tvac"]["+30 °C / 10 mbar x1.2"]))
    limpio = lambda R: {k: ({kk: vv for kk, vv in v.items() if kk not in ("t", "T", "env")} if k != "tvac" else v) for k, v in R.items()}
    json.dump({"A": limpio(RA), "B": limpio(RB), "sensibilidad": sens}, open("out/casos_ab.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)

    fig, ax = plt.subplots(2, 2, figsize=(13, 8))
    for a, sc in zip(ax.flat, ESCENARIOS):
        ra, rb = RA[sc.nombre], RB[sc.nombre]
        a.plot(ra["t"], ra["env"], color="0.6", ls="--", label="Aire de la góndola")
        a.plot(ra["t"], ra["T"], color="tab:blue", lw=2, label="A: sin resistencia")
        a.plot(rb["t"], rb["T"], color="tab:red", lw=2, label="B: + resistencia 3 W")
        a.axhline(0, color="k", lw=0.8, ls=":"); a.axhline(-40, color="purple", lw=0.8, ls=":")
        a.axvspan(sc.t_on, sc.t_fin_flot + sc.descenso_h, color="0.95")
        a.set_title(sc.nombre); a.grid(alpha=.3); a.set_ylabel("Placa más fría (°C)"); a.set_xlabel("Horas desde el lanzamiento")
    ax[0, 0].legend(fontsize=8, loc="lower left")
    fig.suptitle("Placa SDR/OBC más fría: A (sin resistencia) frente a B (resistencia fija de 3 W), XPS 30 mm")
    fig.tight_layout(); fig.savefig("out/historias_ab.png", dpi=150)

    for k in [s.nombre for s in ESCENARIOS]:
        print(k, "A", {x: round(RA[k][x], 1) for x in ("min", "max", "caja_min", "h_bajo_m40", "h_bajo_m20", "h_bajo_0")},
              "B", {x: round(RB[k][x], 1) for x in ("min", "max", "caja_min", "h_bajo_m40", "h_bajo_m20", "h_bajo_0")})
    print("TVAC A", {k: round(v, 1) for k, v in RA["tvac"].items()})
    print("TVAC B", {k: round(v, 1) for k, v in RB["tvac"].items()})
    for s in sens:
        print(s[0], [round(x, 1) for x in s[1:]])

# ECHO · cálculos y simulaciones de la caja (BEXUS)

Código de las cuentas y simulaciones de la caja de ECHO: estructura, cargas y térmico.
Cada script se ejecuta solo, saca los resultados por pantalla y guarda un `.json` (y en
algunos una gráfica) en su carpeta `out/`.

Necesita Python 3 con `numpy`, `scipy` y `matplotlib`:

```
pip install numpy scipy matplotlib
```

**Diseño (el que dan todos los scripts por defecto):** caja de aluminio 250 x 250 x 150 mm por dentro
(chapa de 1 mm, base de 2 mm y pared de atrás de 4 mm) con XPS de 25 mm (15 mm en la cara de atrás),
300 x 294 x 200 mm por fuera, sin resistencia ni calefactor, 16 W disipados dentro. La IMU va
integrada en la placa de potencia.

**Forma rápida (Windows + Anaconda):** doble clic en `ECHO_simulaciones.bat`, elegir el número y Enter.

## calculos/

| Script | Qué hace |
|---|---|
| `cargas.py` | Cuentas a mano: masa, cargas 10 g / 5 g, tornillos, tacos, placa base, tablero, spine board, venteo, antenas, eléctrico y térmico en régimen permanente |
| `extra_mecanico.py` | Dilataciones XPS/aluminio y FR4/aluminio, rango del XPS, espuma de abajo, reparto del calor del CM5 en la pared y gel de sílice |

## termico/ (ejecutar desde esta carpeta)

| Script | Qué hace | Tarda |
|---|---|---|
| `echo_termico.py` | Modelo de nodos: vuelo, TVAC, barrido de espuma, sensibilidad, calefactor | ~10 s |
| `casos_ab.py` | Comparación sin resistencia (A) y con una resistencia fija de 3 W (B) | ~15 s |
| `montecarlo.py [N] [mm]` | Sortea los datos inseguros N veces (por defecto 1000 y 25 mm) | ~2,5 min |
| `mapa_espesor_anclajes.py` | Espesor de XPS frente a conductancia de los anclajes | ~10 s |
| `convergencia.py` | Capas de espuma, paso de tiempo y balance de energía | ~5 s |
| `extra.py [mm]` | Laboratorio, flotación hasta 9 h, 6 h esperando en la rampa, cara de fuera del XPS y salto placa-caja | ~30 s |
| `condensacion.py` | Placa contra pared en cada fase del vuelo y tiempo de espera al recuperar la caja | ~1 s |
| `humedad.py` | Vapor al cerrar la caja, escarcha, agua total, gel de sílice y cartucho | < 1 s |
| `termostato.py` | Por qué la SDR tiene que ser de −40 °C: calefactor que haría falta con una SDR comercial | ~10 s |
| `termostato_final.py` | Opcional: calefactor de 3 y 5 W con termostato (se enciende por debajo de −25 °C) | ~1 min |

Los anclajes y cables no se saben seguros: en los casos fríos se usan 0,10 + 0,05 W/K y en los
calientes 0,03 + 0,01 W/K, que es lo que pone peor cada caso.

## estructura/ (ejecutar desde esta carpeta)

| Script | Qué hace | Tarda |
|---|---|---|
| `placa_base.py` | Flexión de la placa base: Timoshenko, serie de Navier y diferencias finitas | < 1 s |
| `modos_caja.py` | Los 6 modos de la caja sobre los 4 tacos | < 1 s |
| `choque.py` | Golpe de 10 g vertical y 5 g horizontal de distintas duraciones | ~10 s |
| `antena.py` | Antena sin tirantes: mástil empotrado, tornillos M4, frecuencia y golpe lateral | < 1 s |
| `venteo.py` | Presión dentro de la caja en la subida y la bajada | ~5 min |

## calculix/ (comprobación en 3D con un programa de terceros)

CalculiX (ccx) es gratis y libre (GPL). En Windows viene dentro de PrePoMax; en Linux
`sudo apt install calculix-ccx`. Instrucciones completas en `calculix/COMO_USARLO.md`.

```
python caja_ccx.py                              # diseño final, los dos casos, malla de 20 mm (~4 min por caso)
python caja_ccx.py --xps 20 --pared-atras 6     # otra geometría cualquiera
python ver_frd.py frio_xps25-15_pared4_malla20  # dibuja un resultado
```

## figuras.py (ejecutar desde echo-simulaciones, después de los demás)

Hace las gráficas que no hacen los scripts y las guarda en `figuras/`.

## Resultados que deberían salir

| Script | Resultado |
|---|---|
| `echo_termico.py` | Peor caso frío: SDR −32,3 °C. Nominal −14,4 °C. TVAC +30 °C / 10 mbar al 120 %: 75,6 °C |
| `montecarlo.py` | Frío: 1,2 % por debajo de −40 °C. TVAC: peor 78,7 °C, ninguno por encima de 85 °C |
| `mapa_espesor_anclajes.py` | 25 mm cumple de 0,02 a 0,20 W/K; con 0,30 W/K llega a −40,6 °C (el modelo de nodos va unos 3 °C del lado frío) |
| `convergencia.py` | 10 capas −32,34 °C, 40 capas −32,09 °C; balance de energía cuadra |
| `extra.py` | Flotación de 9 h: −32,3 °C; cara de fuera del XPS −59,4 °C |
| `condensacion.py` | En vuelo, las placas siempre por encima de la pared; al recuperar, esperar 2 h antes de abrir |
| `humedad.py` | Como mucho 0,10 g de agua dentro; cartucho de 22 g de gel con 1,15 Pa de pérdida de carga |
| `termostato.py` | Con una SDR comercial harían falta unos 25 W y 130 Wh: por eso tiene que ser de −40 °C |
| `termostato_final.py` | 5 W: peor caso frío −27,2 °C, extremo −34,8 °C, hasta 25,8 Wh |
| `cargas.py` | Masa de diseño 3,3 kg; peor tornillo 139,6 N; OBC a mano en TVAC 75,7 °C |
| `extra_mecanico.py` | XPS sin pegar: FOS 4,8 a tracción; spine board 0,10 mm frente a 0,2 mm de holgura |
| `placa_base.py` | w = 1,08 mm y σ ≈ 16 MPa por los tres métodos |
| `modos_caja.py` | 18,8 / 18,9 / 29,0 / 38,6 / 48,9 / 49,6 Hz |
| `choque.py` | Peor fuerza en un taco 124 N; 4,1 mm de desplazamiento lateral |
| `antena.py` | Peor tornillo M4 155 N, 98 Hz |
| `venteo.py` | Menos de 2 Pa con dos agujeros, con la malla y con uno tapado |
| `caja_ccx.py` | Frío: SDR −27,2 °C. TVAC 120 %: CM5 81,4 °C de media, 81,9 °C de máxima |

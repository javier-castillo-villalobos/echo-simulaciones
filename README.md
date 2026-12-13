# ECHO - cálculos y simulaciones de la caja (BEXUS)

Aquí tengo las cuentas y simulaciones que he hecho para la caja de ECHO (estructura, cargas y térmico) dentro del Málaga Space Team.
Cada script va por separado: saca los resultados por pantalla y guarda un `.json` (algunos también una gráfica) en `out/`.

Hace falta Python 3 con numpy, scipy y matplotlib:

```
pip install numpy scipy matplotlib
```

**Forma rápida (Windows + Anaconda):** doble clic en `ECHO_simulaciones.bat`, elegir el número de la simulación y Enter. Con `T` las lanza todas seguidas y guarda la salida en `resultados_todas.txt`.

Diseño de partida: caja de aluminio de 250 x 250 x 150 mm, 30 mm de XPS alrededor, sin resistencia ni calefactor (caso A) y 16 W disipados dentro.

## calculos/

- `cargas.py`: las cuentas a mano (masa, cargas de 10 g / 5 g, tornillos, tacos, placa base, tablero, spine board, venteo, antenas, eléctrico y térmico en permanente).

## termico/

Hay que ejecutarlos desde dentro de la carpeta.

| Script | Qué hace | Tiempo aprox. |
|---|---|---|
| `echo_termico.py` | Modelo de nodos: vuelo, TVAC, barrido de espuma, sensibilidad y calefactor | 10 s |
| `casos_ab.py` | Caso A (sin resistencia) contra B (resistencia fija de 3 W) | 10 s |
| `montecarlo.py [N] [mm]` | Sorteo de los datos que no están claros, N veces (por defecto 1000 y 30 mm) | 2-3 min |
| `mapa_espesor_anclajes.py` | Espesor de XPS contra conductancia de los anclajes | 10 s |
| `convergencia.py` | Capas de espuma, paso de tiempo y balance de energía | 5 s |
| `termostato.py` | Calefactor con termostato para la SDR (por si es la comercial) | 10 s |
| `condensacion.py` | Placas contra pared en cada fase (encendida y apagada) y cuánto esperar para abrir la caja | 1 s |
| `humedad.py` | Vapor al cerrar, escarcha en subida y bajada, gel de sílice y cartucho | <1 s |

Los anclajes y los cables todavía no están medidos, así que en los casos fríos uso 0,10 + 0,05 W/K y en los calientes 0,03 + 0,01 W/K (lo peor para cada caso).

## estructura/

También se ejecutan desde su carpeta.

| Script | Qué hace | Tiempo aprox. |
|---|---|---|
| `placa_base.py` | Flexión de la placa base por Timoshenko, Navier y diferencias finitas | <1 s |
| `modos_caja.py` | Los 6 modos de la caja sobre los 4 tacos | <1 s |
| `choque.py` | Golpes de 10 g vertical y 5 g horizontal con distintas duraciones | 10 s |
| `antena.py` | Antena sin tirantes: mástil, tornillos M4, frecuencia y golpe lateral | <1 s |
| `venteo.py` | Presión dentro de la caja en subida y bajada (agujeros y respiraderos de membrana) | 5 min |

## Lo que me sale

| Script | Resultado |
|---|---|
| `cargas.py` | Peor tornillo 129,2 N (258 N con FOS 2); caja en frío -28,8 °C; CM5 en TVAC 80,2 °C |
| `casos_ab.py` | Peor frío: A -30,3 °C, B -25,0 °C. TVAC +30 °C / 10 mbar al 120 %: A 80,6 °C, B 89,8 °C |
| `montecarlo.py 1000 30` | Frío: el 5 % peor por debajo de -36,3 °C, 0,5 % bajo -40 °C. TVAC: máximo 83,7 °C, ninguno pasa de 85 °C |
| `montecarlo.py 1000 40` | TVAC: 4,5 % de casos por encima de 85 °C |
| `mapa_espesor_anclajes.py` | Solo 30 mm cumple en todo el rango de 0,02 a 0,30 W/K |
| `convergencia.py` | 10 capas -30,31 °C, 40 capas -30,07 °C; el balance cuadra |
| `termostato.py` | Con la SDR comercial en el peor frío harían falta unos 20 W y 90 Wh |
| `condensacion.py` | En vuelo las placas siempre más calientes que la pared (+0,2 a +0,5 K); al recuperar quedan 0,7 K por debajo, hay que esperar 2 h para abrir |
| `humedad.py` | Como mucho 0,10 g de agua dentro (0,36 µm en las paredes); cartucho de 22 g de gel con 1,15 Pa de pérdida de carga |
| `placa_base.py` | w = 1,08 mm y unos 16 MPa con los tres métodos |
| `modos_caja.py` | 19,5 / 19,5 / 29,2 / 40,5 / 50,0 / 50,0 Hz |
| `choque.py` | Lo peor: 15,6 g con un golpe vertical de 20 ms; 3,7 mm de desplazamiento lateral |
| `antena.py` | Peor tornillo M4 155 N, mástil 25,7 MPa, 98 Hz |
| `venteo.py` | Menos de 2 Pa con dos agujeros, con la malla y con uno tapado |

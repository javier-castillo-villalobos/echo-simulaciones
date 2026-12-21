# CalculiX: cómo usarlo, cambiar la caja y comprobar el resultado

Aquí está la comprobación en 3D de la caja de ECHO, hecha con CalculiX (programa de elementos finitos
gratis y libre, licencia GPL). El script `caja_ccx.py` monta la caja, se la pasa a CalculiX y compara
el resultado con nuestro modelo de nodos (`../termico/echo_termico.py`).

## Qué hay en esta carpeta

| Fichero | Qué es |
|---|---|
| `caja_ccx.py` | Genera la malla y el fichero de CalculiX (.inp), lo resuelve y saca las temperaturas |
| `ver_frd.py` | Dibuja el resultado (.frd) sin abrir ningún programa: pared de atrás y corte horizontal |
| `*.frd` | Resultados ya calculados, para abrirlos en PrePoMax (ver abajo) |
| `out/*.json` | Temperaturas de cada caso calculado (media, mínima y máxima de cada placa y de la caja) |
| `out/*.png` | Los dibujos de `ver_frd.py` |

Los nombres dicen la geometría: `xps25-15` = 25 mm de XPS y 15 mm en la cara de atrás,
`pared4` = pared de atrás de 4 mm, `malla20` = celdas de 20 mm.

Resultados que van incluidos:

| Caso | Fichero | Lo que tiene que salir |
|---|---|---|
| Diseño final, TVAC +30 °C al 120 % | `tvac_caliente_xps25-15_pared4_malla20.frd` | CM5 81,4 °C de media, 81,9 de máxima |
| Diseño final, peor caso frío | `frio_xps25-15_pared4_malla20.frd` | SDR −27,2 °C |

## 1. Instalar (una vez)

**Python** 3 con `pip install numpy scipy matplotlib`.

**CalculiX (ccx):**

- **Windows:** descarga PrePoMax (gratis, https://prepomax.fs.um.si/downloads/). Lleva CalculiX dentro:
  busca el ejecutable de ccx en la carpeta de PrePoMax (en la subcarpeta del solver, un `ccx*.exe`) y
  dile al script dónde está, en la misma ventana desde la que lo vas a ejecutar:
  ```
  set CCX=C:\ruta\a\PrePoMax\Solver\ccx_dynamic.exe
  ```
  (pon la ruta real que veas en tu carpeta). Otra opción es WSL (Ubuntu dentro de Windows) y hacer lo de Linux.
- **Linux / WSL:** `sudo apt install calculix-ccx`.

Para comprobar que funciona: `ccx -v` (o la ruta completa en Windows) tiene que decir la versión.

## 2. Ejecutar

Desde esta carpeta (`calculix/`):

```
python caja_ccx.py                                   # diseño final, los dos casos, ~4 min por caso
python caja_ccx.py --solo tvac_caliente              # solo un caso (frio o tvac_caliente)
python caja_ccx.py --xps 20 --pared-atras 6          # otra geometría (ejemplo)
python caja_ccx.py --paso 10                         # malla fina (~25 min por caso)
python caja_ccx.py --solo-inp                        # solo escribe el .inp, sin resolverlo
python ver_frd.py tvac_caliente_xps25-15_pared4_malla20   # dibuja el resultado
```

Opciones:

| Opción | Qué cambia | Por defecto |
|---|---|---|
| `--xps N` | Espesor del XPS en mm (todas las caras) | 25 |
| `--xps-atras N` | Espesor del XPS de la cara de atrás (la del CM5) | 15 (si pones `--xps`, igual que `--xps`) |
| `--pared-atras N` | Espesor de la pared de aluminio de atrás en mm | 4 |
| `--paso N` | Tamaño máximo de celda en mm (20 rápido, 10 fino) | 20 |
| `--solo caso` | `frio` o `tvac_caliente` | los dos |

Cada ejecución saca por pantalla, para la SDR, el CM5, la potencia y la caja, la temperatura de CalculiX
al lado de la de nuestro modelo, y guarda `out/calculix_<geometría>.json` y el `<caso>_<geometría>.frd`.

## 3. Cambiar la geometría

Todo lo que no es una opción está al principio de `caja_ccx.py`, en el bloque
`===== MEDIDAS: CAMBIA AQUÍ LA GEOMETRÍA =====` (en metros; `mm = 1e-3`). Ejes: x de izquierda a
derecha, y de delante a atrás, z de abajo arriba; el origen es la esquina de dentro de delante a la
izquierda, sobre la placa base.

| Variable | Qué es |
|---|---|
| `L`, `Hc` | Interior de la caja: 0,25 (ancho y fondo) y 0,15 (alto) |
| `TA`, `TB` | Chapa de las paredes (1 mm) y placa base (2 mm) |
| `NX` | Número de capas de elementos en el espesor del XPS |
| `TP` | Espesor de los pads |
| `SDR`, `PWR`, `CM5` | Caja que ocupa cada placa: `x=(desde, hasta)`, `y=(...)`, `z=(...)` |
| `ANC` | Posición de los 4 anclajes bajo la base |
| `CAB` | Por dónde salen los cables (pared derecha) |

Y en la parte de abajo (`if __name__ == "__main__":`):

| Qué | Dónde |
|---|---|
| Conductancia de cada pad (SDR 7,5, CM5 5, potencia 2 W/K) | `G_pad` |
| Potencia de cada placa (4, 9 y 3 W, al 80 % en frío y al 120 % en el TVAC) | `P={...}` de cada caso |
| Temperatura y presión de cada caso | `T_amb` y la llamada a `referencia(...)` |
| Conductancia de anclajes y cables | `h_anc` y `h_cab` (h · 1 cm² = conductancia de cada columna) |

Ejemplo: para mover el CM5 al centro de la pared de atrás, cambia
`CM5 = dict(x=(30 * mm, 85 * mm), ...)` por `CM5 = dict(x=(97 * mm, 152 * mm), ...)` y vuelve a ejecutar.

Si mueves una placa, que no se solape con otra ni con las paredes. El script no lo comprueba.

## 4. Ver el resultado

- **Rápido:** `python ver_frd.py <caso>` → `out/<caso>.png`.
- **En PrePoMax:** File → Open → elige el `.frd`. En el árbol de resultados, `NDTEMP` → `T`. Puedes
  girar la caja, cortarla (Section view) y leer la temperatura de cualquier punto (Query).
  Ojo: el `.inp` lleva radiación entre superficies (`*RADIATE ... CR`) y `*FILM` en cada cara, y es mejor
  resolverlo con el script y abrir solo el `.frd`.

## 5. Cómo comprobar que está bien

1. **Que acaba:** el script dice `ok` en cada caso. Si dice `FALLO`, abajo saca el final de lo que
   escribió CalculiX.
2. **Que no depende de la malla:** el mismo caso con `--paso 20` y con `--paso 10` tiene que dar casi lo
   mismo. Hecho: SDR en frío −24,39 frente a −24,33 °C; CM5 en caliente (diseño final) 81,9 frente a 82,0 °C.
3. **Que cuadra con nuestro modelo donde tiene que cuadrar:** la temperatura media de la caja tiene que
   salir a pocos grados del modelo de nodos (columna `echo_termico`). Si sale muy distinta, algo está mal.
4. **Que tiene sentido físico:** en `ver_frd.py` lo más caliente tiene que estar en las placas y la espuma
   tiene que bajar de temperatura de dentro afuera. En caliente nada puede quedar por debajo de 30 °C (el
   aire de la cámara), y en frío nada por debajo de −57 °C.
5. **Cuenta a mano del punto caliente** (documento C, 8.8): R = ln(r₂/r₁) / (2π·k·t) = 1,48 K/W con 1 mm,
   o sea unos 16 °C sobre la media de la pared con 10,8 W. CalculiX da 17 °C.

## Qué simplifica este modelo

- Régimen permanente: no hace el vuelo en el tiempo (eso lo hace `echo_termico.py`).
- Las placas son bloques macizos que dan su potencia repartida. No se ven los componentes de cada placa.
- La convección de fuera es un coeficiente h fijo, sacado de la correlación de nuestro modelo.
- La pared de atrás más gruesa se modela subiendo su k en proporción al espesor, con la misma malla.
  Lo que importa es cómo reparte el calor a lo largo de la pared, y eso va con k · t.

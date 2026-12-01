# Simulación de un ciclotrón en Python

Proyecto 18 de la guía *Proyectos de Física Computacional con Python*
(curso de Herramientas Computacionales para la Física).

**Autores:** Wilmar Esteban Botina Jojoa, Esteban Rodrigo Enriquez Muñoz, Andrea Jimena Coral Jojoa y Hayber Adrian Erazo Alvear · **Institución:** Universidad de Nariño · **Año:** 2026

**Repositorio:** https://github.com/wilmarbotina/ciclotron

## Descripción


Simulación numérica del movimiento de una partícula cargada en un ciclotrón:
un campo magnético uniforme B curva la trayectoria y un campo eléctrico
oscilante, localizado en el hueco entre las "des", la acelera en cada cruce.
La órbita resultante es una espiral que termina al alcanzar el radio R.

El proyecto incluye:

- Integrador de Boris (clásico y relativista) con campo eléctrico en el hueco.
- Validación: conservación de energía, orden de convergencia y periodo
  independiente de la energía.
- Estudios físicos: fase de la radiofrecuencia (RF), desajuste de frecuencia,
  protón / deuterón / partícula alfa y corrección relativista.
- Límite energético del ciclotrón de campo uniforme frente al voltaje, con
  comparación con una estimación analítica.
- Registro de la fase de la RF en cada cruce del hueco.
- Ciclotrón isócrono (campo magnético creciente con el radio).

## Modelo físico

- Movimiento en el plano (x, y) con B = B ẑ uniforme (salvo en el estudio isócrono).
- Campo eléctrico solo dentro del hueco |x| < g/2:
  E(t) = (V0 / g) cos(ω_RF t + φ), con ω_RF = ω_c (1 + δ).
- Frecuencia ciclotrón: ω_c = qB/m (clásica) o qB/(γm) (relativista);
  periodo T = 2π/ω_c.
- Radio de la órbita: r = p/(qB). Energía teórica al llegar a R:
  E = (qBR)² / (2m) (clásica) o la que corresponde a p = qBR (relativista).
- La partícula parte del origen, en reposo, y la simulación termina cuando
  √(x² + y²) ≥ R (o tras 500 periodos si no llega).
- Isócrono: B(r) = B0 / √(1 − (ω0 r / c)²), que mantiene constante la
  frecuencia de giro.

Parámetros por defecto (`src/modelo.py`):

| Parámetro | Valor |
|---|---|
| Campo magnético B | 1.0 T |
| Voltaje entre las des V0 | 50 kV |
| Ancho del hueco g | 1 cm |
| Radio máximo R | 0.5 m |
| Fase inicial φ | 0 |
| Desajuste δ | 0 |
| Pasos por periodo | 800 |

El estudio isócrono usa B0 = 1.5 T y R = 0.75 m (con V0 = 50 kV), porque con
los parámetros por defecto el efecto es muy pequeño.

## Estructura del repositorio

```
ciclotron/
├── README.md
├── requirements.txt
├── notebooks/01_prototipo.ipynb   # prototipo en Jupyter y resumen de estudios
├── src/
│   ├── modelo.py           # constantes y clase Ciclotron (física)
│   ├── simulacion.py       # integrador de Boris, barrido de fase, CSV
│   ├── graficas.py         # figuras 01 y 02
│   ├── validacion.py       # pruebas de validación, figuras 03 y 04
│   ├── estudios.py         # desajuste de frecuencia y partículas, figuras 05 y 06
│   ├── relativista.py      # Boris relativista, figuras 07 y 08
│   ├── barrido_voltaje.py  # límite energético vs voltaje, figura 09
│   ├── cruces.py           # fase de la RF en cada cruce, figuras 10 y 11
│   └── isocrono.py         # ciclotrón isócrono, figura 12
├── resultados/             # tablas CSV generadas
├── figuras/                # figuras en PNG y PDF
├── datos/                  # parámetros de las simulaciones (sin datos externos de entrada)
└── informe/                # informe (LaTeX y PDF) y póster
```

## Instalación

Requiere Python 3 (probado con 3.12) en Linux.

```bash
git clone https://github.com/wilmarbotina/ciclotron.git
cd ciclotron
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Ejecución

Ejecutar desde la raíz del proyecto y **en este orden**, porque `graficas.py`
lee los CSV que genera `simulacion.py`. Los tiempos son aproximados y dependen
del equipo:

```bash
python src/simulacion.py       # espiral y barrido de fase     (~30 s)
python src/graficas.py         # figuras 01 y 02
python src/validacion.py       # validación, figuras 03 y 04
python src/estudios.py         # desajuste y partículas        (1-2 min)
python src/relativista.py      # corrección relativista        (1-2 min)
python src/barrido_voltaje.py  # límite vs voltaje, figura 09  (unos segundos)
python src/cruces.py           # fase en cada cruce, 10 y 11   (unos segundos)
python src/isocrono.py         # ciclotrón isócrono, figura 12 (unos segundos)
```

Los resultados se guardan en `resultados/` (CSV) y las figuras en `figuras/`
(PNG a 300 dpi y PDF vectorial). El notebook de `notebooks/` lee esos CSV y
figuras en sus secciones 10 a 13, así que conviene ejecutar antes los scripts.

## Resultados principales

### Caso base (protón, parámetros por defecto)

| Resultado | Valor |
|---|---|
| Energía final simulada | 11.35 MeV |
| Energía teórica en R (clásica) | 11.97 MeV |
| Vueltas hasta R | 117.5 |
| Ganancia media por vuelta | ≈ 97 keV (ideal 2·qV0 = 100 keV) |

### Validación (`validacion.py`)

| Prueba | Resultado |
|---|---|
| Conservación de la energía con V0 = 0 | variación máxima 7.3e-15 en 50 periodos |
| Error del radio frente a dt | decrece con pendiente -2.00 (segundo orden) |
| Periodo medido para 0.1 a 10 MeV | 65.5958 ns, idéntico (T teórico 65.5945 ns) |

### Estudios físicos

- **Fase de la RF:** φ = 0 y φ = π son equivalentes (117.5 vueltas); con
  φ = π/2 llega a R en 209.5 vueltas.
- **Desajuste de frecuencia (clásico):** con φ = 0 el protón llega a R para
  δ de -0.25 % a +0.1 % y no llega para ±0.5 % ni para +0.25 %. La curva no es
  simétrica; el registro de fase por cruce lo explica (ver más abajo).
- **Partículas:** deuterón (5.60 MeV, 55.5 vueltas) y alfa (11.28 MeV, 57.5
  vueltas) alcanzan la mitad y casi la misma energía que el protón, como
  predice la teoría.
- **Relativista:** la energía teórica en R baja a 11.90 MeV. Con RF exacta
  (δ = 0) el protón no llega a R: su energía oscila en ciclos, con un primer
  pico de 4.94 MeV en la vuelta 69. Con δ = -0.4 % (360 vueltas) y -0.6 %
  (159 vueltas, 11.39 MeV) sí llega; el mejor caso es -0.6 %.

### Límite energético frente al voltaje (`barrido_voltaje.py`)

Con campo uniforme, la fase de la RF se desliza hasta 90° y la aceleración se
anula: T_max = (γ-1)mc² con (γ-1) = √(2V0/(π mc²)) (V0 en MV, mc² en MeV), es
decir, T_max ∝ √V0 e independiente de B y de R.

- Pendiente log-log de la simulación: **0.51** (analítica: 0.50).
- Para V0 ≥ 50 kV la simulación queda entre 0.90 y 0.94 de la estimación
  analítica (a 50 kV: 4.94 MeV simulados frente a 5.46 MeV).
- A 10 y 20 kV la razón baja a 0.81 y 0.85, y a 5 kV vuelve a 0.98: esta falta
  de monotonía **no está explicada**.

### Fase en cada cruce (`cruces.py`)

- La fase efectiva inicial es de unos 13-14°, no 0° (en los primeros cruces:
  25.6°, 14.9°, 13.9°).
- El primer máximo de energía ocurre con fase 90.4° (4.94 MeV, vuelta 69).
- La fase se desliza 360°·δ por vuelta (diferencias de 1.3 % o menos con lo
  medido).
- La asimetría del desajuste se debe a que la fase inicial es positiva (ventana
  más larga para δ < 0) y a que, tras frenarse, el protón se relanza con otra
  fase. Por qué el relanzamiento ocurre con esas fases concretas no se ha
  analizado.

### Ciclotrón isócrono (`isocrono.py`)

Con B0 = 1.5 T, R = 0.75 m y V0 = 50 kV (energía teórica en R: 58.8 MeV con
campo uniforme y 67.2 MeV con campo isócrono):

- Con campo uniforme el protón alcanza un primer pico de 4.7 MeV (vuelta 68) y
  no llega a R.
- Con campo isócrono la fase se mantiene en ≈ 16° y el protón llega a R con
  ≈ 65.8 MeV en 676 vueltas.

## Limitaciones y preguntas abiertas

- Modelo 2D con campo eléctrico uniforme y borde abrupto en el hueco; sin
  focalización vertical (en un isócrono real el campo creciente desenfoca
  verticalmente y se corrige con sectores) ni efectos de borde del campo
  magnético. Una sola partícula, sin carga espacial.
- La partícula parte del reposo en el centro del hueco, lo que fija una fase
  efectiva inicial distinta de la nominal.
- La energía final queda ≈ 5 % por debajo de (qBR)²/2m porque la espiral no
  está centrada y la partícula toca R con un radio de órbita menor que R.
- El **número de vueltas es sensible** a perturbaciones pequeñas (varía en
  varias vueltas con el paso temporal o con correcciones relativistas de
  ~1e-5); la energía final es más estable. Con N = 200, 800 y 3200 pasos por
  periodo se obtienen 113.5, 117.5 y 116.5 vueltas.
- Las energías máximas del barrido de voltaje dependen del criterio usado para
  detectar el primer máximo (caída de 10·qV0 respecto al máximo acumulado).
  No se ha estudiado cuánto cambian con otro umbral.
- Para los casos que no llegan a R, la energía de la última fila se evalúa tras
  500 periodos y no es un resultado final: se reporta la energía máxima
  alcanzada o el primer máximo.

## Informe y póster

En `informe/` están el informe científico (`informe.tex` y `informe.pdf`) y el póster de exposición.
El póster incluye además una aplicación a la producción de ¹⁸F para PET, desarrollada por un compañero
del grupo; su código se incorporará en una carpeta independiente y no forma parte de las instrucciones
de este README.

## Reproducibilidad

Todo el código es determinista: no usa números aleatorios, así que
ejecutando los scripts se obtienen los mismos CSV y figuras.

## Referencias

- Guía de proyectos: J. A. Betancourt, *Propuesta de proyectos de Física
  Computacional con Python* (2026).
- Borrador de referencia del Proyecto 18 proporcionado por el profesor
  (`P18-Ciclotron.ipynb`), de donde proviene el planteamiento de la comparación
  con el límite analítico y del estudio isócrono.
- J. P. Boris, "Relativistic plasma simulation: optimization of a hybrid
  code", Proc. 4th Conf. Numerical Simulation of Plasmas (1970).

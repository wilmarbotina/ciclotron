# Simulación de un ciclotrón en Python

Proyecto 18 de la guía *Proyectos de Física Computacional con Python*
(curso de Herramientas Computacionales para la Física).

**Autor:** [Tu nombre] · **Curso / institución:** [completar] · **Año:** 2026

## Descripción

Simulación numérica del movimiento de una partícula cargada en un ciclotrón:
un campo magnético uniforme B curva la trayectoria y un campo eléctrico
oscilante, localizado en el hueco entre las "des", la acelera en cada cruce.
La órbita resultante es una espiral que termina al alcanzar el radio R.

El proyecto incluye:

- Integrador de Boris (clásico y relativista) con campo eléctrico en el hueco.
- Validación: conservación de energía, orden de convergencia y periodo
  independiente de la energía.
- Estudios físicos: fase de la RF, desajuste de frecuencia, protón / deuterón /
  partícula alfa y corrección relativista.

## Modelo físico

- Movimiento en el plano (x, y) con B = B ẑ uniforme.
- Campo eléctrico solo dentro del hueco |x| < g/2:
  E(t) = (V0 / g) cos(ω_RF t + φ), con ω_RF = ω_c (1 + δ).
- Frecuencia ciclotrón: ω_c = qB/m; periodo T = 2π/ω_c.
- Radio de la órbita: r = mv/(qB). Energía teórica al llegar a R:
  E = (qBR)² / (2m) (clásica) o p = qBR (relativista).
- La partícula parte del origen, en reposo, y la simulación termina cuando
  √(x² + y²) ≥ R.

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

## Estructura del repositorio

```
ciclotron/
├── README.md
├── requirements.txt
├── notebooks/01_prototipo.ipynb   # prototipo inicial en Jupyter
├── src/
│   ├── modelo.py        # constantes y clase Ciclotron (física)
│   ├── simulacion.py    # integrador de Boris, barrido de fase, CSV
│   ├── graficas.py      # figuras 01 y 02
│   ├── validacion.py    # pruebas de validación, figuras 03 y 04
│   ├── estudios.py      # desajuste de frecuencia y partículas, figuras 05 y 06
│   └── relativista.py   # Boris relativista, figuras 07 y 08
├── resultados/          # tablas CSV generadas
├── figuras/             # figuras en PNG y PDF
├── datos/
└── informe/
```

## Instalación

Requiere Python 3 (probado con 3.12) en Linux.

```bash
git clone <URL-del-repositorio>
cd ciclotron
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Ejecución

Ejecutar desde la raíz del proyecto y **en este orden**, porque `graficas.py`
lee los CSV que genera `simulacion.py`:

```bash
python src/simulacion.py    # espiral y barrido de fase   (~30 s)
python src/graficas.py      # figuras 01 y 02
python src/validacion.py    # validación, figuras 03 y 04
python src/estudios.py      # desajuste y partículas      (1-2 min)
python src/relativista.py   # corrección relativista      (1-2 min)
```

Los resultados se guardan en `resultados/` (CSV) y las figuras en `figuras/`
(PNG a 300 dpi y PDF vectorial).

## Resultados principales

Protón con los parámetros por defecto:

| Resultado | Valor |
|---|---|
| Energía final simulada | 11.35 MeV |
| Energía teórica en R (clásica) | 11.97 MeV |
| Vueltas hasta R | 117.5 |
| Ganancia media por vuelta | ≈ 97 keV (ideal 2·qV0 = 100 keV) |

Validación (`validacion.py`):

| Prueba | Resultado |
|---|---|
| Conservación de la energía con V0 = 0 | variación máxima 7.3e-15 en 50 periodos |
| Error del radio frente a dt | decrece con pendiente -2.00 (segundo orden) |
| Periodo medido para 0.1 a 10 MeV | 65.5958 ns, idéntico (T teórico 65.5945 ns) |

Estudios físicos:

- **Fase de la RF:** φ = 0 y φ = π son equivalentes (117.5 vueltas); con
  φ = π/2 llega a R en 209.5 vueltas.
- **Desajuste de frecuencia (clásico):** con φ = 0 el protón llega a R para
  δ de -0.25 % a +0.1 % y no llega para ±0.5 % ni para +0.25 %. La curva no es
  simétrica y su origen queda como pregunta abierta.
- **Partículas:** deuterón (5.60 MeV, 55.5 vueltas) y alfa (11.28 MeV, 57.5
  vueltas) alcanzan la mitad y casi la misma energía que el protón, como
  predice la teoría.
- **Relativista:** la energía teórica en R baja a 11.90 MeV. Con RF exacta
  (δ = 0) el protón no llega a R; con δ = -0.4 % y -0.6 % sí llega
  (el mejor caso: -0.6 %, 159 vueltas, 11.39 MeV).

## Limitaciones

- Modelo 2D con campo eléctrico uniforme y borde abrupto en el hueco; sin
  focalización vertical ni efectos de borde del campo magnético.
- La energía final queda ≈ 5 % por debajo de (qBR)²/2m porque la espiral no
  está centrada y la partícula toca R con un radio de órbita menor que R.
- El **número de vueltas es sensible** a perturbaciones pequeñas (varía en
  varias vueltas con el paso temporal o con correcciones relativistas de
  ~1e-5); la energía final es más estable. Con N = 200, 800 y 3200 pasos por
  periodo se obtienen 113.5, 117.5 y 116.5 vueltas.
- Para los casos que no llegan a R, la energía se evalúa tras 500 periodos y no
  es un resultado final: se reporta la energía máxima alcanzada.

## Reproducibilidad

Todo el código es determinista: no usa números aleatorios, así que
ejecutando los scripts se obtienen los mismos CSV y figuras.

## Referencias

- Guía de proyectos: J. A. Betancourt, *Propuesta de proyectos de Física
  Computacional con Python* (2026).
- J. P. Boris, "Relativistic plasma simulation: optimization of a hybrid
  code", Proc. 4th Conf. Numerical Simulation of Plasmas (1970).

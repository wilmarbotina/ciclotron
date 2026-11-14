"""Estudios físicos: desajuste de frecuencia y distintas partículas."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from modelo import Ciclotron, Q_P
from simulacion import simular
from graficas import guardar

RAIZ = Path(__file__).resolve().parent.parent

M_D = 3.3435837724e-27      # kg, deuterón
M_ALFA = 6.6446573357e-27   # kg, partícula alfa


def resumen(c, df):
    return {
        "E_final_MeV": df.E_MeV.iloc[-1],
        "vueltas": df.t.iloc[-1] / c.periodo,
        "llego_a_R": bool(np.hypot(df.x.iloc[-1], df.y.iloc[-1]) >= c.R),
    }


def estudio_frecuencia():
    deltas = [-0.01, -0.005, -0.0025, -0.001, 0.0, 0.001, 0.0025, 0.005, 0.01]
    filas = []
    for d in deltas:
        c = Ciclotron(delta=d)
        fila = {"delta": d}
        fila.update(resumen(c, simular(c)))
        filas.append(fila)
        print(f"delta = {d*100:6.2f} % | E_final = {fila['E_final_MeV']:6.2f} MeV | "
              f"vueltas = {fila['vueltas']:6.1f} | llegó a R: {fila['llego_a_R']}")
    tabla = pd.DataFrame(filas)
    tabla.to_csv(RAIZ / "resultados" / "desajuste_frecuencia.csv", index=False)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    fallo = ~tabla.llego_a_R
    for a, col, etiqueta in [(ax[0], "E_final_MeV", "E final (MeV)"),
                             (ax[1], "vueltas", "vueltas simuladas")]:
        a.plot(100 * tabla.delta, tabla[col], "o-")
        a.plot(100 * tabla.delta[fallo], tabla[col][fallo], "rx", ms=10,
               label="no llegó a R")
        a.set_xlabel("desajuste de frecuencia δ (%)")
        a.set_ylabel(etiqueta)
        a.grid(True)
    ax[0].legend()
    fig.tight_layout()
    guardar(fig, "figura_05_desajuste_frecuencia")


def estudio_particulas():
    particulas = {
        "protón": (Q_P, 1.67262192e-27),
        "deuterón": (Q_P, M_D),
        "alfa": (2 * Q_P, M_ALFA),
    }
    filas = []
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for nombre, (q, m) in particulas.items():
        c = Ciclotron(q=q, m=m)
        df = simular(c)
        r = resumen(c, df)
        filas.append({
            "particula": nombre,
            "T_ns": c.periodo * 1e9,
            "E_teorica_MeV": c.energia_teorica_MeV(),
            "E_final_MeV": r["E_final_MeV"],
            "razon_E": r["E_final_MeV"] / c.energia_teorica_MeV(),
            "vueltas": r["vueltas"],
            "llego_a_R": r["llego_a_R"],
        })
        ax.plot(df.t / c.periodo, df.E_MeV, label=nombre)
    tabla = pd.DataFrame(filas)
    print(tabla.to_string(index=False))
    tabla.to_csv(RAIZ / "resultados" / "particulas.csv", index=False)

    ax.set_xlabel("vueltas (t / T)")
    ax.set_ylabel("E (MeV)")
    ax.set_title("Misma máquina, distintas partículas")
    ax.legend()
    ax.grid(True)
    fig.tight_layout()
    guardar(fig, "figura_06_particulas")


def main():
    (RAIZ / "resultados").mkdir(exist_ok=True)
    estudio_frecuencia()
    estudio_particulas()


if __name__ == "__main__":
    main()

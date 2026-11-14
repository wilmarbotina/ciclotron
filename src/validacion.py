"""Validación del integrador y del modelo del ciclotrón."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from modelo import Ciclotron, MEV
from simulacion import simular
from graficas import guardar

RAIZ = Path(__file__).resolve().parent.parent


def orbita_libre(E_MeV, N, n_periodos=5):
    """Protón con V0 = 0 (solo campo magnético) y energía cinética E_MeV."""
    c = Ciclotron(V0=0.0, R=10.0)
    v0 = np.sqrt(2 * E_MeV * MEV / c.m)
    df = simular(c, pasos_por_periodo=N, max_periodos=n_periodos, vx0=v0)
    return c, v0, df.iloc[:-1].reset_index(drop=True)


def val_conservacion_energia():
    """V1: sin campo eléctrico la energía debe conservarse."""
    c, v0, df = orbita_libre(1.0, 200, n_periodos=50)
    dE = (df.E_MeV - df.E_MeV.iloc[0]) / df.E_MeV.iloc[0]
    print(f"V1 | max |ΔE/E0| en 50 periodos = {np.max(np.abs(dE)):.2e}")

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(df.t * 1e6, dE)
    ax.set_xlabel("t (µs)")
    ax.set_ylabel("ΔE / E0")
    ax.set_title("Conservación de la energía (V0 = 0)")
    ax.grid(True)
    fig.tight_layout()
    guardar(fig, "figura_03_conservacion_energia")


def val_convergencia():
    """V2: el error del radio debe bajar como dt^2."""
    Ns = np.array([50, 100, 200, 400, 800])
    errores = []
    for N in Ns:
        c, v0, df = orbita_libre(1.0, N)
        r_teo = c.radio_orbita(v0, 0.0)
        r = np.hypot(df.x - df.x.mean(), df.y - df.y.mean())
        errores.append(np.max(np.abs(r - r_teo)) / r_teo)
    errores = np.array(errores)
    pendiente = np.polyfit(np.log(Ns), np.log(errores), 1)[0]

    for N, e in zip(Ns, errores):
        print(f"V2 | N = {N:4d} | error radio = {e:.2e}")
    print(f"V2 | pendiente log-log = {pendiente:.2f} (esperada: -2)")

    pd.DataFrame({"N": Ns, "error_radio": errores}).to_csv(
        RAIZ / "resultados" / "convergencia_boris.csv", index=False)

    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.loglog(Ns, errores, "o-", label="simulación")
    ax.loglog(Ns, errores[0] * (Ns[0] / Ns) ** 2, "r--", label="pendiente -2")
    ax.set_xlabel("pasos por periodo, N")
    ax.set_ylabel("error relativo del radio")
    ax.set_title("Convergencia del integrador de Boris")
    ax.legend()
    ax.grid(True, which="both")
    fig.tight_layout()
    guardar(fig, "figura_04_convergencia_boris")


def periodo_medido(df):
    """Periodo a partir de los cruces ascendentes de x por cero."""
    x, t = df.x.values, df.t.values
    i = np.where((x[:-1] < 0) & (x[1:] >= 0))[0]
    t_cruce = t[i] - x[i] * (t[i + 1] - t[i]) / (x[i + 1] - x[i])
    return np.mean(np.diff(t_cruce))


def val_periodo():
    """V3: el periodo no depende de la energía."""
    filas = []
    for E in [0.1, 1.0, 5.0, 10.0]:
        c, v0, df = orbita_libre(E, 400, n_periodos=10)
        Tm = periodo_medido(df)
        filas.append({"E_MeV": E, "T_medido_ns": Tm * 1e9,
                      "error_relativo": abs(Tm - c.periodo) / c.periodo})
    tabla = pd.DataFrame(filas)
    print("V3 | periodo medido vs energía:")
    print(tabla)
    tabla.to_csv(RAIZ / "resultados" / "periodo_vs_energia.csv", index=False)


def main():
    (RAIZ / "resultados").mkdir(exist_ok=True)
    val_conservacion_energia()
    val_convergencia()
    val_periodo()


if __name__ == "__main__":
    main()

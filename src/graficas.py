"""Figuras del proyecto del ciclotrón."""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from modelo import Ciclotron

RAIZ = Path(__file__).resolve().parent.parent


def guardar(fig, nombre):
    (RAIZ / "figuras").mkdir(exist_ok=True)
    fig.savefig(RAIZ / "figuras" / f"{nombre}.png", dpi=300)
    fig.savefig(RAIZ / "figuras" / f"{nombre}.pdf")
    plt.close(fig)


def fig_espiral(df, c):
    fig, ax = plt.subplots(1, 2, figsize=(11, 5))

    ax[0].plot(df.x * 100, df.y * 100, lw=0.6)
    ax[0].axvspan(-c.gap * 50, c.gap * 50, color="orange", alpha=0.4, label="hueco")
    ax[0].set_aspect("equal")
    ax[0].set_xlabel("x (cm)")
    ax[0].set_ylabel("y (cm)")
    ax[0].set_title("Trayectoria en espiral")
    ax[0].legend()

    ax[1].plot(df.t * 1e6, df.E_MeV)
    ax[1].axhline(c.energia_teorica_MeV(), color="r", ls="--", label="E teórica en R")
    ax[1].set_xlabel("t (µs)")
    ax[1].set_ylabel("E (MeV)")
    ax[1].set_title("Energía vs tiempo")
    ax[1].legend()

    for a in ax:
        a.grid(True)
    fig.tight_layout()
    guardar(fig, "figura_01_espiral")


def fig_barrido_fase(bf):
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))

    ax[0].plot(bf.phi_pi, bf.vueltas, "o-")
    ax[0].set_xlabel("φ (unidades de π)")
    ax[0].set_ylabel("vueltas hasta R")

    ax[1].plot(bf.phi_pi, bf.E_final_MeV, "o-")
    ax[1].set_xlabel("φ (unidades de π)")
    ax[1].set_ylabel("E final (MeV)")

    for a in ax:
        a.grid(True)
    fig.tight_layout()
    guardar(fig, "figura_02_barrido_fase")


def main():
    c = Ciclotron()
    fig_espiral(pd.read_csv(RAIZ / "resultados" / "espiral_N800.csv"), c)
    fig_barrido_fase(pd.read_csv(RAIZ / "resultados" / "barrido_fase.csv"))
    print("Figuras guardadas en figuras/")


if __name__ == "__main__":
    main()

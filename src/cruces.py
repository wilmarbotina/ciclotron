"""Fase de la radiofrecuencia en cada cruce del hueco."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from modelo import Ciclotron
from simulacion import simular
from relativista import simular_rel
from graficas import guardar

RAIZ = Path(__file__).resolve().parent.parent


def cruces_desde_trayectoria(df, c):
    """Registra cada salida del hueco: instante, energía, radio y fase del RF.

    La fase está referida al pico de aceleración: 0 grados significa que el campo
    acelera al máximo en el sentido en que la partícula cruza (+x o -x);
    +/-90 grados, que el campo no acelera; mas allá de +/-90, la frena."""
    x = df.x.values
    dentro = np.abs(x) < c.gap / 2
    idx = np.where(dentro[:-1] & ~dentro[1:])[0] + 1          # primer paso fuera del hueco
    t = df.t.values[idx]
    sentido = np.sign(x[idx])                                   # +1 sale por x>0; -1 por x<0
    fase = c.omega_rf * t + c.phi
    fase = np.where(sentido < 0, fase - np.pi, fase)
    fase = (fase + np.pi) % (2 * np.pi) - np.pi                 # en (-180, 180]
    return pd.DataFrame({
        "vuelta": (np.arange(len(idx)) + 1) / 2,
        "t_s": t,
        "T_MeV": df.E_MeV.values[idx],
        "r_m": np.hypot(x[idx], df.y.values[idx]),
        "fase_grados": np.degrees(fase),
        "sentido": sentido,
    })


def pendiente_fase(cr, v0=20, v1=60):
    """Pendiente de la fase (grados por vuelta) entre las vueltas v0 y v1."""
    s = cr[(cr.vuelta >= v0) & (cr.vuelta <= v1)]
    fase = np.degrees(np.unwrap(np.radians(s.fase_grados.values)))
    return np.polyfit(s.vuelta.values, fase, 1)[0]


def main():
    (RAIZ / "resultados").mkdir(exist_ok=True)

    # 1. Relativista, V0 = 50 kV, RF exacta: la fase se desliza hasta 90 grados
    c = Ciclotron(V0=50e3, R=50.0)
    cr = cruces_desde_trayectoria(simular_rel(c), c)
    cr.to_csv(RAIZ / "resultados" / "cruces_relativista_50kV.csv", index=False)
    i_pico = cr.T_MeV[cr.vuelta <= 150].idxmax()
    print(f"Relativista 50 kV | fase en los primeros cruces: {cr.fase_grados.iloc[0]:.1f}, "
          f"{cr.fase_grados.iloc[4]:.1f}, {cr.fase_grados.iloc[10]:.1f} grados")
    print(f"Relativista 50 kV | primer pico: {cr.T_MeV[i_pico]:.2f} MeV en la vuelta "
          f"{cr.vuelta[i_pico]:.0f}, con fase {cr.fase_grados[i_pico]:.1f} grados")

    s = cr[cr.vuelta <= 150]
    fig, ax = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
    ax[0].plot(s.vuelta, s.T_MeV, ".", ms=3)
    ax[0].set_ylabel("energía (MeV)")
    ax[1].plot(s.vuelta, s.fase_grados, ".", ms=3)
    ax[1].axhline(90, color="r", ls="--", label="±90°: la aceleración se anula")
    ax[1].axhline(-90, color="r", ls="--")
    ax[1].set_ylabel("fase del RF (grados)")
    ax[1].set_xlabel("vuelta")
    ax[1].legend()
    for a in ax:
        a.grid(True)
    ax[0].set_title("Protón relativista, $V_0=50$ kV, RF exacta")
    fig.tight_layout()
    guardar(fig, "figura_10_fase_relativista")

    # 2. Clásico con desajuste: la fase se desliza 360*delta grados por vuelta
    filas = []
    fig, ax = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
    for d, color in [(-0.0025, "tab:blue"), (0.0, "tab:green"), (0.0025, "tab:red")]:
        c = Ciclotron(delta=d)
        cr = cruces_desde_trayectoria(simular(c), c)
        ax[0].plot(cr.vuelta, cr.T_MeV, ".", ms=2, color=color, label=f"δ = {d*100:+.2f} %")
        ax[1].plot(cr.vuelta, cr.fase_grados, ".", ms=2, color=color)
    for d in [-0.0025, -0.001, 0.0, 0.001, 0.0025]:
        c = Ciclotron(delta=d)
        cr = cruces_desde_trayectoria(simular(c), c)
        filas.append({"delta_pct": d * 100,
                      "fase_inicial_grados": cr.fase_grados[cr.vuelta >= 10].iloc[0],
                      "pendiente_medida_gr_por_vuelta": pendiente_fase(cr),
                      "pendiente_teorica_gr_por_vuelta": 360 * d})
    tabla = pd.DataFrame(filas)
    print(tabla.to_string(index=False))
    tabla.to_csv(RAIZ / "resultados" / "deslizamiento_fase.csv", index=False)

    ax[0].set_ylabel("energía (MeV)")
    ax[0].legend()
    ax[1].axhline(90, color="k", ls="--", lw=0.8)
    ax[1].axhline(-90, color="k", ls="--", lw=0.8)
    ax[1].set_ylabel("fase del RF (grados)")
    ax[1].set_xlabel("vuelta")
    for a in ax:
        a.grid(True)
    ax[0].set_title("Protón clásico con desajuste de frecuencia")
    fig.tight_layout()
    guardar(fig, "figura_11_fase_desajuste")


if __name__ == "__main__":
    main()

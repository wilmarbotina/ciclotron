"""Ciclotrón isócrono: el campo magnético crece con el radio, B(r) = gamma(r) B0."""
from pathlib import Path
import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from modelo import Ciclotron, MEV
from relativista import simular_rel, C_LUZ
from cruces import cruces_desde_trayectoria
from graficas import guardar

RAIZ = Path(__file__).resolve().parent.parent


def campo_B_isocrono(c, r):
    """B(r) = B0 / sqrt(1 - (omega0 r / c)^2): mantiene constante la frecuencia de giro."""
    beta = c.omega * r / C_LUZ
    return c.B / math.sqrt(1 - beta**2)


def simular_iso(c, pasos_por_periodo=800, max_periodos=1000):
    dt = c.periodo / pasos_por_periodo
    x = y = ux = uy = t = 0.0
    filas = [(t, x, y, 1.0)]
    for _ in range(max_periodos * pasos_por_periodo):
        B = campo_B_isocrono(c, math.hypot(x, y))
        Ex = c.campo_E(x, t + dt / 2)
        ux += c.q * Ex / c.m * dt / 2
        gamma = math.sqrt(1 + (ux**2 + uy**2) / C_LUZ**2)
        tb = c.q * B / (c.m * gamma) * dt / 2
        s = 2 * tb / (1 + tb**2)
        uxp = ux + uy * tb
        uyp = uy - ux * tb
        ux, uy = ux + uyp * s, uy - uxp * s
        ux += c.q * Ex / c.m * dt / 2
        gamma = math.sqrt(1 + (ux**2 + uy**2) / C_LUZ**2)
        x += ux / gamma * dt
        y += uy / gamma * dt
        t += dt
        filas.append((t, x, y, gamma))
        if math.hypot(x, y) >= c.R:
            break
    df = pd.DataFrame(filas, columns=["t", "x", "y", "gamma"])
    df["E_MeV"] = (df.gamma - 1) * c.m * C_LUZ**2 / MEV
    return df


def energia_extraccion_MeV(c, B_en_R):
    """Energía cinética de una órbita de radio R en un campo B_en_R (p = q B R)."""
    pc = c.q * B_en_R * c.R * C_LUZ
    mc2 = c.m * C_LUZ**2
    return (math.sqrt(pc**2 + mc2**2) - mc2) / MEV


def main():
    (RAIZ / "resultados").mkdir(exist_ok=True)
    # Configuración propia de este estudio: con 1 T y 0.5 m el efecto isócrono es pequeño
    c = Ciclotron(B=1.5, R=0.75, V0=50e3)
    B_R = campo_B_isocrono(c, c.R)
    print(f"B0 = {c.B} T | f = {1 / c.periodo / 1e6:.2f} MHz | R = {c.R} m | B(R)/B0 = {B_R / c.B:.4f}")
    print(f"E teórica en R: campo uniforme = {energia_extraccion_MeV(c, c.B):.1f} MeV | "
          f"isócrono = {energia_extraccion_MeV(c, B_R):.1f} MeV")

    df_u = simular_rel(c, max_periodos=300)                     # campo uniforme
    df_i = simular_iso(c, max_periodos=1000)                    # campo isócrono
    cr_u = cruces_desde_trayectoria(df_u, c)
    cr_i = cruces_desde_trayectoria(df_i, c)
    cr_i.to_csv(RAIZ / "resultados" / "cruces_isocrono.csv", index=False)

    llego = math.hypot(df_i.x.iloc[-1], df_i.y.iloc[-1]) >= c.R
    print(f"Isócrono | E_final = {df_i.E_MeV.iloc[-1]:.1f} MeV | vueltas = {df_i.t.iloc[-1] / c.periodo:.0f} "
          f"| llegó a R: {llego} | fase media (vueltas 50-300) = "
          f"{cr_i.fase_grados[(cr_i.vuelta >= 50) & (cr_i.vuelta <= 300)].mean():.1f} grados")
    i_pico = cr_u.T_MeV[cr_u.vuelta <= 100].idxmax()
    print(f"Uniforme | primer pico = {cr_u.T_MeV[i_pico]:.2f} MeV en la vuelta {cr_u.vuelta[i_pico]:.0f} "
          f"(no llega a R)")

    r = np.linspace(0, c.R, 100)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    ax[0].plot(r * 100, [campo_B_isocrono(c, ri) / c.B for ri in r])
    ax[0].set_xlabel("radio (cm)"); ax[0].set_ylabel("$B(r)/B_0$")
    ax[0].set_title("Perfil de campo isócrono")
    ax[1].plot(cr_u.vuelta[cr_u.vuelta <= 250], cr_u.T_MeV[cr_u.vuelta <= 250], ".", ms=2, label="campo uniforme")
    ax[1].plot(cr_i.vuelta, cr_i.T_MeV, ".", ms=2, label="campo isócrono")
    ax[1].set_xlabel("vuelta"); ax[1].set_ylabel("energía (MeV)"); ax[1].legend()
    ax[1].set_title("Energía")
    ax[2].plot(cr_u.vuelta[cr_u.vuelta <= 250], cr_u.fase_grados[cr_u.vuelta <= 250], ".", ms=2, label="campo uniforme")
    ax[2].plot(cr_i.vuelta, cr_i.fase_grados, ".", ms=2, label="campo isócrono")
    ax[2].axhline(90, color="k", ls="--", lw=0.8); ax[2].axhline(-90, color="k", ls="--", lw=0.8)
    ax[2].set_xlabel("vuelta"); ax[2].set_ylabel("fase del RF (grados)"); ax[2].legend()
    ax[2].set_title("Fase en cada cruce")
    for a in ax:
        a.grid(True)
    fig.tight_layout()
    guardar(fig, "figura_12_isocrono")


if __name__ == "__main__":
    main()

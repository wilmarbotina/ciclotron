"""Simulación del ciclotrón con el integrador de Boris."""
from pathlib import Path
import numpy as np
import pandas as pd
from modelo import Ciclotron, MEV

RAIZ = Path(__file__).resolve().parent.parent


def simular(c, pasos_por_periodo=800, max_periodos=500, vx0=0.0):
    dt = c.periodo / pasos_por_periodo
    tb = c.q * c.B / c.m * dt / 2
    s = 2 * tb / (1 + tb**2)

    x = y = vy = t = 0.0
    vx = vx0
    filas = [(t, x, y, vx, vy)]

    for _ in range(max_periodos * pasos_por_periodo):
        Ex = c.campo_E(x, t + dt / 2)
        vx += c.q * Ex / c.m * dt / 2            # medio paso eléctrico
        vxp = vx + vy * tb                       # rotación magnética
        vyp = vy - vx * tb
        vx, vy = vx + vyp * s, vy - vxp * s
        vx += c.q * Ex / c.m * dt / 2            # medio paso eléctrico
        x += vx * dt
        y += vy * dt
        t += dt
        filas.append((t, x, y, vx, vy))
        if np.hypot(x, y) >= c.R:
            break

    df = pd.DataFrame(filas, columns=["t", "x", "y", "vx", "vy"])
    df["E_MeV"] = 0.5 * c.m * (df.vx**2 + df.vy**2) / MEV
    return df


def barrido_fase(fases, pasos_por_periodo=800):
    filas = []
    for ph in fases:
        c = Ciclotron(phi=ph)
        df = simular(c, pasos_por_periodo)
        filas.append({
            "phi_pi": ph / np.pi,
            "E_final_MeV": df.E_MeV.iloc[-1],
            "vueltas": df.t.iloc[-1] / c.periodo,
            "llego_a_R": bool(np.hypot(df.x.iloc[-1], df.y.iloc[-1]) >= c.R),
        })
    return pd.DataFrame(filas)


def main():
    (RAIZ / "resultados").mkdir(exist_ok=True)

    c = Ciclotron()
    df = simular(c)
    df.to_csv(RAIZ / "resultados" / "espiral_N800.csv", index=False)
    print(f"E final: {df.E_MeV.iloc[-1]:.2f} MeV | "
          f"vueltas: {df.t.iloc[-1] / c.periodo:.1f} | "
          f"E teórica en R: {c.energia_teorica_MeV():.2f} MeV")

    fases = np.array([0, 0.25, 0.5, 0.75, 1.0]) * np.pi
    bf = barrido_fase(fases)
    bf.to_csv(RAIZ / "resultados" / "barrido_fase.csv", index=False)
    print(bf)


if __name__ == "__main__":
    main()

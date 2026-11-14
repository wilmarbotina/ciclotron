"""Ciclotrón con corrección relativista (Boris relativista)."""
from pathlib import Path
import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from modelo import Ciclotron, MEV
from simulacion import simular
from graficas import guardar

RAIZ = Path(__file__).resolve().parent.parent
C_LUZ = 299792458.0  # m/s


def simular_rel(c, pasos_por_periodo=800, max_periodos=500, c_luz=C_LUZ):
    dt = c.periodo / pasos_por_periodo
    x = y = ux = uy = t = 0.0          # u = gamma * v
    filas = [(t, x, y, 1.0)]

    for _ in range(max_periodos * pasos_por_periodo):
        Ex = c.campo_E(x, t + dt / 2)
        ux += c.q * Ex / c.m * dt / 2                      # medio paso eléctrico
        gamma = math.sqrt(1 + (ux**2 + uy**2) / c_luz**2)
        tb = c.q * c.B / (c.m * gamma) * dt / 2            # rotación con ω_c/γ
        s = 2 * tb / (1 + tb**2)
        uxp = ux + uy * tb
        uyp = uy - ux * tb
        ux, uy = ux + uyp * s, uy - uxp * s
        ux += c.q * Ex / c.m * dt / 2                      # medio paso eléctrico
        gamma = math.sqrt(1 + (ux**2 + uy**2) / c_luz**2)
        x += ux / gamma * dt
        y += uy / gamma * dt
        t += dt
        filas.append((t, x, y, gamma))
        if math.hypot(x, y) >= c.R:
            break

    df = pd.DataFrame(filas, columns=["t", "x", "y", "gamma"])
    df["E_MeV"] = (df.gamma - 1) * c.m * c_luz**2 / MEV
    return df


def energia_teorica_rel_MeV(c):
    """Energía cinética para una órbita de radio R: p = qBR."""
    pc = c.q * c.B * c.R * C_LUZ
    mc2 = c.m * C_LUZ**2
    return (math.sqrt(pc**2 + mc2**2) - mc2) / MEV


def resumen(c, df):
    return {
        "E_final_MeV": df.E_MeV.iloc[-1],
        "E_max_MeV": df.E_MeV.max(),
        "vueltas": df.t.iloc[-1] / c.periodo,
        "llego_a_R": bool(math.hypot(df.x.iloc[-1], df.y.iloc[-1]) >= c.R),
    }


def main():
    (RAIZ / "resultados").mkdir(exist_ok=True)
    c = Ciclotron()
    print(f"E teórica en R | clásica = {c.energia_teorica_MeV():.2f} MeV | "
          f"relativista = {energia_teorica_rel_MeV(c):.2f} MeV")

    # 1. Límite clásico: con c enorme debe reproducir la simulación clásica
    r_lim = resumen(c, simular_rel(c, c_luz=1e10))
    r_cla = resumen(c, simular(c))
    print(f"Límite clásico | c=1e10: {r_lim['E_final_MeV']:.3f} MeV, {r_lim['vueltas']:.1f} vueltas"
          f" | clásico: {r_cla['E_final_MeV']:.3f} MeV, {r_cla['vueltas']:.1f} vueltas")

    # 2. Clásico vs relativista con RF exacta (delta = 0)
    df_cla = simular(c)
    df_rel = simular_rel(c)
    r = resumen(c, df_rel)
    print(f"Relativista δ=0 | E_final = {r['E_final_MeV']:.2f} MeV | "
          f"vueltas = {r['vueltas']:.1f} | llegó a R: {r['llego_a_R']}")

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(df_cla.t / c.periodo, df_cla.E_MeV, label="clásico")
    ax.plot(df_rel.t / c.periodo, df_rel.E_MeV, label="relativista")
    ax.axhline(energia_teorica_rel_MeV(c), color="r", ls="--", label="E teórica rel. en R")
    ax.set_xlabel("vueltas (t / T)")
    ax.set_ylabel("E (MeV)")
    ax.set_title("Protón: clásico vs relativista (δ = 0)")
    ax.legend()
    ax.grid(True)
    fig.tight_layout()
    guardar(fig, "figura_07_clasico_vs_relativista")

    # 3. Barrido de desajuste negativo con dinámica relativista
    filas = []
    for d in [0.0, -0.002, -0.004, -0.006, -0.008, -0.010]:
        cd = Ciclotron(delta=d)
        fila = {"delta": d}
        fila.update(resumen(cd, simular_rel(cd)))
        filas.append(fila)
        print(f"rel. delta = {d*100:6.2f} % | E_max = {fila['E_max_MeV']:6.2f} MeV | "
              f"vueltas = {fila['vueltas']:6.1f} | llegó a R: {fila['llego_a_R']}")
    tabla = pd.DataFrame(filas)
    tabla.to_csv(RAIZ / "resultados" / "relativista_delta.csv", index=False)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    fallo = ~tabla.llego_a_R
    for a, col, etiqueta in [(ax[0], "E_max_MeV", "E máxima alcanzada (MeV)"),
                             (ax[1], "vueltas", "vueltas simuladas")]:
        a.plot(100 * tabla.delta, tabla[col], "o-")
        a.plot(100 * tabla.delta[fallo], tabla[col][fallo], "rx", ms=10,
               label="no llegó a R")
        a.set_xlabel("desajuste de frecuencia δ (%)")
        a.set_ylabel(etiqueta)
        a.grid(True)
    ax[0].legend()
    fig.tight_layout()
    guardar(fig, "figura_08_relativista_delta")


if __name__ == "__main__":
    main()

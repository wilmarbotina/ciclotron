"""Barrido de voltaje: energía máxima del ciclotrón clásico frente a la estimación analítica."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from modelo import Ciclotron
from relativista import simular_rel
from graficas import guardar

RAIZ = Path(__file__).resolve().parent.parent
MC2 = 938.27208816   # MeV, energía en reposo del protón


def energia_max_analitica(V0_kV):
    """T_max (MeV) cuando el desfase acumulado de la RF llega a 90 grados.
    (gamma - 1) = sqrt(2 V0 / (pi mc^2)), con V0 en MV y mc^2 en MeV."""
    return np.sqrt(2 * V0_kV * 1e-3 / (np.pi * MC2)) * MC2


def primer_maximo(df, umbral_MeV):
    """Primer máximo de la energía: se da por alcanzado cuando la energía cae
    más de umbral_MeV por debajo del máximo acumulado (pérdida de sincronismo)."""
    E = df.E_MeV.values
    maximo = np.maximum.accumulate(E)
    cae = np.where(E < maximo - umbral_MeV)[0]
    if len(cae) == 0:
        return None, None                       # no se detectó un máximo
    i = np.argmax(E[:cae[0] + 1])
    return E[i], df.t.values[i]


def barrido_voltaje(voltajes_kV, pasos_por_periodo=800, max_periodos=500):
    filas = []
    for V in voltajes_kV:
        c = Ciclotron(V0=V * 1e3, R=50.0)        # R grande: la partícula no se extrae
        df = simular_rel(c, pasos_por_periodo, max_periodos)
        T_max, t_max = primer_maximo(df, umbral_MeV=10 * V * 1e-3)   # 10 qV0 = 5 vueltas de ganancia
        fila = {
            "V0_kV": V,
            "T_max_sim_MeV": T_max,
            "vuelta_del_maximo": None if t_max is None else t_max / c.periodo,
            "T_max_analitica_MeV": energia_max_analitica(V),
        }
        fila["razon_sim_analitica"] = (np.nan if T_max is None
                                       else T_max / fila["T_max_analitica_MeV"])
        filas.append(fila)
        print(f"V0 = {V:5.0f} kV | T_max sim = {fila['T_max_sim_MeV']:6.2f} MeV "
              f"(vuelta {fila['vuelta_del_maximo']:5.0f}) | analítica = {fila['T_max_analitica_MeV']:6.2f} MeV "
              f"| razón = {fila['razon_sim_analitica']:.2f}")
    return pd.DataFrame(filas)


def main():
    (RAIZ / "resultados").mkdir(exist_ok=True)
    tabla = barrido_voltaje([5, 10, 20, 50, 100, 200])
    tabla.to_csv(RAIZ / "resultados" / "energia_max_voltaje.csv", index=False)

    pendiente = np.polyfit(np.log(tabla.V0_kV), np.log(tabla.T_max_sim_MeV), 1)[0]
    print(f"Pendiente log-log de la simulación = {pendiente:.2f} (analítica: 0.50)")

    V = np.logspace(np.log10(tabla.V0_kV.min()), np.log10(tabla.V0_kV.max()), 100)
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    ax.loglog(tabla.V0_kV, tabla.T_max_sim_MeV, "o", label="simulación (primer máximo)")
    ax.loglog(V, energia_max_analitica(V), "-", label="desfase de 90° (analítico)")
    ax.set_xlabel("voltaje del hueco $V_0$ (kV)")
    ax.set_ylabel("energía máxima (MeV)")
    ax.set_title("Límite energético del ciclotrón clásico")
    ax.legend()
    ax.grid(True, which="both")
    fig.tight_layout()
    guardar(fig, "figura_09_energia_max_voltaje")


if __name__ == "__main__":
    main()

"""Modelo físico del ciclotrón."""
from dataclasses import dataclass
import numpy as np

Q_P = 1.602176634e-19    # C, carga del protón
M_P = 1.67262192e-27     # kg, masa del protón
MEV = 1.602176634e-13    # J por MeV


@dataclass
class Ciclotron:
    B: float = 1.0        # T
    V0: float = 50e3      # V
    gap: float = 0.01     # m
    R: float = 0.5        # m
    phi: float = 0.0      # fase de la RF en t = 0
    delta: float = 0.0    # desajuste relativo de la frecuencia RF
    q: float = Q_P
    m: float = M_P

    @property
    def omega(self):
        return self.q * self.B / self.m

    @property
    def periodo(self):
        return 2 * np.pi / self.omega

    @property
    def omega_rf(self):
        return self.omega * (1 + self.delta)

    def campo_E(self, x, t):
        """Campo eléctrico en x: solo existe dentro del hueco."""
        if abs(x) < self.gap / 2:
            return (self.V0 / self.gap) * np.cos(self.omega_rf * t + self.phi)
        return 0.0

    def energia_teorica_MeV(self):
        return (self.q * self.B * self.R) ** 2 / (2 * self.m) / MEV

    def radio_orbita(self, vx, vy):
        return self.m * np.hypot(vx, vy) / (self.q * self.B)

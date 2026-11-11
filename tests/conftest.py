"""Configuración común de pytest.

- Agrega ``src/`` al path para importar ``tank_steady`` y ``properties``.
- ``nuevo_tanque``: fábrica del tanque de ``~/CryoEvap/tests/LH2_example.py``
  (d_i = 8 m, d_o = 8,4 m, V = 2033 m³, U_L = U_V = 3,73e-3 W/m²/K, T_air = 293,15 K,
  Q_b = 100 W, η_w = 0,8, techo Neumann, P = 101 325 Pa).
  Con ``fluid="ammonia"`` se usa el MISMO tanque: SUPUESTO, no es un tanque de amoníaco real.
"""
import os
import sys

import numpy as np
import pytest

SRC = os.path.join(os.path.dirname(__file__), "..", "src")
if SRC not in sys.path:
    sys.path.insert(0, os.path.abspath(SRC))

from cryoevap.cryogens import Cryogen  # noqa: E402
from tank_steady import TankSteady  # noqa: E402

# Parámetros de LH2_example.py
D_I, D_O, V_TANK, T_AIR = 8.0, 8.4, 2033.0, 293.15
U_L = U_V = 3.73e-3
Q_B, Q_ROOF, ETA_W, P = 100.0, 0.0, 0.8, 101325.0


def crear_tanque(cls=TankSteady, fluid="hydrogen", LF=0.9, dz=0.1, U_V_=U_V, eta_w=ETA_W):
    """Crea un tanque con la configuración de LH2_example.py y malla de paso ``dz`` [m]."""
    t = cls(D_I, D_O, V_TANK, LF)
    t.set_HeatTransProps(U_L, U_V_, T_AIR, Q_B, Q_ROOF, eta_w=eta_w)
    cg = Cryogen(name=fluid)
    cg.set_coolprops(P)
    t.cryogen = cg
    t.U_roof = 0
    n = 1 + int(round(t.l_V / dz))
    t.z_grid = np.linspace(0, 1, n)
    return t


@pytest.fixture
def nuevo_tanque():
    """Fábrica: ``nuevo_tanque(fluid=..., LF=..., dz=..., cls=..., U_V_=..., eta_w=...)``."""
    return crear_tanque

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


def crear_tanque_amoniaco(U=0.20, LF=0.90, dz=0.05, eta_w=ETA_W, cls=TankSteady,
                          time_interval=3600.0):
    """Tanque de amoniaco refrigerado REALISTA (terminal tipo Mejillones, Chile).

    Parametros con fuente:
    - Amoniaco a -33 C, atmosferico (101.3 kPa). CoolProp: T_sat = 239.8 K.
    - V = 7335 m3  (= 5000 t / 681.6 kg/m3). Tanque de referencia: Belapurkar,
      "Boil-Off in Refrigerated Ammonia Tanks" (cheresources.com/refnh3tanks.pdf).
    - d_i = 22 m, d_o = 22.35 m (aislacion poliuretano 150 mm; Belapurkar).
    - U = 0.15-0.23 W/m2K (central 0.20): k poliuretano ~0.031-0.039 W/mK en el
      rango -33..+18 C (NIST cryogenics, trc.nist.gov) / espesor 150 mm.
    - T_air = 291.6 K (18.4 C): media anual Antofagasta/Mejillones
      (climatestotravel.com/climate/chile/antofagasta).
    - LF = 0.90 (practica operacional).
    Validacion: con este U el modelo da BOR ~0.025 %/dia, bajo el boil-off de
    diseno < 0.04 %/dia reportado por Belapurkar.
    """
    D_I_NH3, D_O_NH3, V_NH3, T_AIR_NH3 = 22.0, 22.35, 7335.0, 291.6
    t = cls(D_I_NH3, D_O_NH3, V_NH3, LF)
    t.set_HeatTransProps(U, U, T_AIR_NH3, Q_b_fixed=None, Q_roof=0, eta_w=eta_w)
    cg = Cryogen(name="ammonia")
    cg.set_coolprops(P)
    t.cryogen = cg
    t.U_roof = 0
    n = 1 + int(round(t.l_V / dz))
    t.z_grid = np.linspace(0, 1, n)
    t.time_interval = time_interval   # solo lo usa el solver transitorio
    return t

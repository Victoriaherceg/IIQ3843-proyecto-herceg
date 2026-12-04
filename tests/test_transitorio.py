"""Tests del solver TRANSITORIO (`src/tank_transient.py`).

Dos familias:
1. **Regresión**: en el caso B (propiedades promediadas) la subclase debe
   reproducir al `Tank` original de CryoEvap. Es el límite de consistencia que
   garantiza que la comparación B vs C mide la modificación y no otra cosa.
2. **Conservación en el tiempo**: el balance de energía del vapor debe cerrar
   por debajo del 1 % (criterio del curso) y mejorar al refinar la malla.
"""
import numpy as np
import pytest
from scipy.integrate import simpson
from cryoevap.storage_tanks import Tank

from conftest import crear_tanque_amoniaco
from tank_transient import TankTransient

T_F = 2 * 86400          # 2 días: cubre el transitorio (tau ~ 28 h)
DZ_REF = 0.025           # malla con la que se reportan los resultados


def _perfil_de_prueba(tk, semilla=0, dT=40.0):
    """Perfil monótono creciente desde T_sat, para evaluar el RHS fuera del estado inicial."""
    n = len(tk.z_grid)
    T = tk.cryogen.T_sat + np.sort(np.random.default_rng(semilla).uniform(0, dT, n))
    T[0] = tk.cryogen.T_sat
    return T


# --------------------------------------------------------------------------
# 1. Regresión contra CryoEvap (caso B)
# --------------------------------------------------------------------------
def test_B_rhs_identico_a_cryoevap():
    """En modo B, dT/dt debe coincidir con el de CryoEvap a precisión de máquina."""
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="B")
    ref = crear_tanque_amoniaco(cls=Tank, dz=0.05)
    T = _perfil_de_prueba(tk)
    d_nuevo = tk.sys_temperature(0.0, T.copy())
    d_ref = ref.sys_temperature(0.0, T.copy())
    assert np.max(np.abs(d_nuevo - d_ref)) < 1e-12 * max(np.max(np.abs(d_ref)), 1.0)


def test_B_Q_VL_identico_a_cryoevap():
    """En modo B, Q_VL usa el promedio de Simpson, igual que CryoEvap."""
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="B")
    ref = crear_tanque_amoniaco(cls=Tank, dz=0.05)
    T = _perfil_de_prueba(tk)
    tk.sys_temperature(0.0, T.copy())      # fija la k de la interfaz
    ref.sys_temperature(0.0, T.copy())     # fija k_V_avg
    assert tk.Q_VL(T) == pytest.approx(ref.Q_VL(T), rel=1e-12)


def test_B_integracion_reproduce_cryoevap():
    """Integrada en el tiempo, la subclase en modo B reproduce al Tank original.

    Las diferencias que quedan son de los integradores (BDF vs RK45), ambos con
    rtol = atol = 1e-6, no del modelo.
    """
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="B")
    sol = tk.evaporar(T_F)
    ref = crear_tanque_amoniaco(cls=Tank, dz=0.05)
    ref.evaporate(T_F)
    assert sol.success and ref.sol.success
    assert np.max(np.abs(sol.y[0] - ref.sol.y[0]) / ref.sol.y[0]) < 1e-5
    assert np.max(np.abs(sol.y[1:, -1] - ref.sol.y[1:, -1])) < 1e-2    # K


# --------------------------------------------------------------------------
# 2. La modificación: k local en la interfaz
# --------------------------------------------------------------------------
def test_C_Q_VL_usa_k_local():
    """En modo C, Q_VL debe usar la k del nodo 0, no el promedio en z."""
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="C")
    T = _perfil_de_prueba(tk)
    pr = tk._ev.evaluar(T)
    tk.sys_temperature(0.0, T.copy())
    dz = (tk.z_grid[1] - tk.z_grid[0]) * tk.l_V
    dTdz = (-3 * T[0] + 4 * T[1] - T[2]) / (2 * dz)
    assert tk.Q_VL(T) == pytest.approx(pr["k"][0] * tk.A_T * dTdz, rel=1e-12)
    # y debe diferir del promedio: si no, el test no estaría midiendo nada
    assert abs(pr["k"][0] - np.mean(pr["k"])) / np.mean(pr["k"]) > 1e-3


def test_C_sin_flags_es_B():
    """Límite de consistencia: C sin propiedades locales reproduce B."""
    tk_C = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="C", local=())
    tk_B = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="B")
    T = _perfil_de_prueba(tk_C)
    assert np.allclose(tk_C.sys_temperature(0.0, T.copy()),
                       tk_B.sys_temperature(0.0, T.copy()), rtol=0, atol=1e-15)


# --------------------------------------------------------------------------
# 3. Conservación en el tiempo
# --------------------------------------------------------------------------
def test_C_conserva_energia_en_el_tiempo():
    """Criterio del curso: el balance de energía del vapor cierra bajo el 1 %."""
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=DZ_REF).configurar(mode="C")
    tk.evaporar(T_F)
    d = tk.reconstruir()
    assert np.isfinite(d["residuo_energia"][1:]).all()
    assert d["max_residuo_energia"] < 1.0


def test_C_residuo_baja_al_refinar():
    """El residuo de C es un efecto de discretización: debe bajar con la malla.

    Se mide sobre el tramo cuasi-estacionario (``residuo_energia_final``), no sobre
    el máximo en todo el tiempo: ese máximo lo domina la capa inicial, que no
    converge al refinar dt y puede subir al refinar la malla.
    Con ``vint_zero=True`` (sin el sesgo de v_int de CryoEvap) la convergencia es
    monótona; con el v_int original el residuo cruza cero en mallas finas.
    """
    r = []
    for dz in (0.05, 0.025):
        tk = crear_tanque_amoniaco(cls=TankTransient, dz=dz).configurar(
            mode="C", vint_zero=True)
        tk.evaporar(T_F)
        r.append(abs(tk.reconstruir()["residuo_energia_final"]))
    assert r[1] < 0.6 * r[0]


def test_C_rhs_contra_referencia_densa():
    """El RHS del caso C debe coincidir con una implementación independiente.

    Sin este test, promediar rho, k o cp en la PDE de C (es decir, BORRAR la
    modificación que define el proyecto) pasa inadvertido: lo detectó la revisión
    numérica como escape de mutación.
    """
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="C")
    T = _perfil_de_prueba(tk)
    pr = tk._ev.evaluar(T)
    rho, k, cp = pr["rho"], pr["k"], pr["cp"]
    cg = tk.cryogen
    # v_z depende de Q_wi y por tanto de Tv_avg, que sys_temperature actualiza al entrar:
    # la referencia debe evaluarse en el MISMO estado o compara dos velocidades distintas.
    cg.Tv_avg = simpson(T, x=tk.z_grid)
    n = len(T)
    dz = (tk.z_grid[1] - tk.z_grid[0]) * tk.l * (1 - tk.LF)
    c = 4 * tk.U_V * tk.d_o / tk.d_i ** 2 * (1 - tk.eta_w)
    v = tk.v_z * cg.rho_V_sat / rho
    v_int = tk.v_z * cg.rho_V_sat / cg.rho_L

    ref = np.zeros(n)
    for i in range(1, n - 1):                      # bucle explícito: implementación distinta
        k_mas = 2 * k[i] * k[i + 1] / (k[i] + k[i + 1])
        k_menos = 2 * k[i - 1] * k[i] / (k[i - 1] + k[i])
        cond = (k_mas * (T[i + 1] - T[i]) - k_menos * (T[i] - T[i - 1])) / dz ** 2
        ref[i] = (cond + c * (tk.T_air - T[i])) / (rho[i] * cp[i]) \
            - (v[i] - v_int) * (T[i] - T[i - 1]) / dz
    ref[-1] = (4 * ref[-2] - ref[-3]) / 3

    obtenido = tk.sys_temperature(0.0, T.copy())
    assert np.max(np.abs(obtenido - ref)) < 1e-12 * np.max(np.abs(ref))


@pytest.mark.parametrize("quitada", ["rho", "k", "cp"])
def test_C_cada_propiedad_local_importa(quitada):
    """Volver promediada UNA propiedad debe cambiar el RHS de forma medible."""
    todas = ("rho", "k", "cp")
    tk_full = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="C")
    tk_menos = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(
        mode="C", local=tuple(x for x in todas if x != quitada))
    T = _perfil_de_prueba(tk_full)
    d1 = tk_full.sys_temperature(0.0, T.copy())
    d2 = tk_menos.sys_temperature(0.0, T.copy())
    assert np.max(np.abs(d1 - d2)) > 1e-3 * np.max(np.abs(d1))


def test_BOR_consistente_con_el_balance():
    """BOR y BOG deben ser consistentes con el calor que entra (detecta constantes mal puestas)."""
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="C")
    tk.evaporar(T_F)
    d = tk.reconstruir()
    cg = tk.cryogen
    dH = cg.h_V - cg.h_L
    B_L_ref = (d["Q_b"] + d["Q_L"] + d["Q_Vw"] + d["Q_VL"]) / dH
    assert np.allclose(d["B_L"], B_L_ref, rtol=1e-12)
    m_L0 = cg.rho_L * d["V_L"][0]
    assert np.allclose(d["BOR"], d["BOG"] * 86400 / m_L0 * 100, rtol=1e-12)


def test_evaporar_es_idempotente():
    """Dos integraciones del mismo objeto deben dar el mismo resultado.

    ``sys_liq_volume`` muta ``self.LF`` durante la corrida; sin restaurarlo, la
    segunda integración arrancaría de un llenado distinto sin avisar.
    """
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="C")
    y1 = tk.evaporar(T_F).y.copy()
    y2 = tk.evaporar(T_F).y
    assert np.allclose(y1, y2, rtol=1e-12, atol=0)


def test_robin_no_implementado():
    """El techo Robin debe fallar explícitamente, no ignorarse en silencio."""
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="C")
    tk.roof_BC = "Robin"
    tk.U_roof = 1.0
    with pytest.raises(NotImplementedError):
        tk.evaporar(T_F)


def test_masa_cierra():
    """Cierre de masa. Es casi tautológico (BOG se DEFINE del balance de masa),
    pero detecta errores de implementación en la reconstrucción."""
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=0.05).configurar(mode="C")
    tk.evaporar(T_F)
    assert tk.reconstruir()["max_residuo_masa"] < 1e-3


def test_solucion_sin_nan_en_malla_fina():
    """BDF emite avisos internos en mallas finas: comprobar que la solución es válida."""
    tk = crear_tanque_amoniaco(cls=TankTransient, dz=0.0125).configurar(mode="C")
    sol = tk.evaporar(T_F)
    assert sol.success and not np.isnan(sol.y).any()

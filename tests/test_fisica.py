"""Tests de propiedades físicas del solver estacionario del vapor (casos B y C).

Tanque: LH2_example.py de CryoEvap (ver conftest), LF = 0,9, dz = 0,1 m.
SUPUESTO: con fluid="ammonia" se usa el MISMO tanque (no es un tanque de amoníaco real).
Criterio de conservación del curso: ``balance["residuo_global"]`` < 1 %.
"""
import numpy as np
import pytest

FLUIDOS = ["hydrogen", "ammonia"]
MODOS = ["B", "C"]
TOL = 1e-9
MAX_ITER = 200


@pytest.mark.parametrize("mode", MODOS)
@pytest.mark.parametrize("fluid", FLUIDOS)
def test_convergencia_iteracion(nuevo_tanque, fluid, mode):
    """Converge antes de max_iter, error final < tol y 0 fallos de CoolProp.
    Falla si la iteración agota max_iter (o se estanca) o si CoolProp devuelve NaN/inf."""
    t = nuevo_tanque(fluid=fluid)
    r = t.solve_steady(mode, tol=TOL, max_iter=MAX_ITER)
    assert r["converged"]
    assert r["n_iter"] < MAX_ITER
    assert r["hist"][-1] < TOL
    assert len(r["hist"]) == r["n_iter"]
    assert sum(r["fallos_coolprop"].values()) == 0, r["fallos_coolprop"]
    assert np.all(np.isfinite(r["T"]))


@pytest.mark.parametrize("mode", MODOS)
@pytest.mark.parametrize("fluid", FLUIDOS)
def test_cotas_temperatura(nuevo_tanque, fluid, mode):
    """T(0) = T_sat (1e-9 K, condición Dirichlet exacta) y T_sat <= T(z) <= T_air
    (principio del máximo: la fuente c(T_air - T) solo empuja hacia T_air).
    Holgura 1e-9 K en las cotas, igual a la tolerancia de la iteración."""
    t = nuevo_tanque(fluid=fluid)
    r = t.solve_steady(mode)
    T, Tsat = r["T"], t.cryogen.T_sat
    assert abs(T[0] - Tsat) < 1e-9
    assert np.all(T >= Tsat - 1e-9)
    assert np.all(T <= t.T_air + 1e-9)
    assert T[-1] > Tsat + 0.1  # no trivial: el vapor se calienta (LH2 ~0,7 K; NH3 ~4,3 K)


@pytest.mark.parametrize("mode", MODOS)
@pytest.mark.parametrize("fluid", FLUIDOS)
def test_monotonia(nuevo_tanque, fluid, mode):
    """Con calor entrando por la pared, T no decrece de la interfaz al techo.
    Holgura -1e-9 K (ruido de la tolerancia de punto fijo). Con techo Neumann el último
    paso puede ser ~0 pero no negativo."""
    t = nuevo_tanque(fluid=fluid)
    r = t.solve_steady(mode)
    dT = np.diff(r["T"])
    assert np.all(dT >= -1e-9), f"min dT = {dT.min():.3e}"
    assert r["T"][-1] - r["T"][0] > 0.1  # no trivial (LH2 ~0,7 K; NH3 ~4,3 K)


@pytest.mark.parametrize("caso", ["U_V=0", "eta_w=1"])
@pytest.mark.parametrize("mode", MODOS)
@pytest.mark.parametrize("fluid", FLUIDOS)
def test_sin_calor_en_vapor(nuevo_tanque, fluid, mode, caso):
    """Sin fuente en el vapor (c = 0) la solución es T = T_sat y Q_VL = 0.
    Tolerancia: 1e-6 K en T (3 órdenes bajo la perturbación inicial de 1e-3 K) y
    |Q_VL| < 1e-6 * Q_b (Q_b = 100 W es la escala de calor restante)."""
    kw = {"U_V_": 0.0} if caso == "U_V=0" else {"eta_w": 1.0}
    t = nuevo_tanque(fluid=fluid, **kw)
    r = t.solve_steady(mode)
    assert np.all(np.isfinite(r["T"]))
    assert np.max(np.abs(r["T"] - t.cryogen.T_sat)) < 1e-6
    assert abs(r["Q_VL"]) < 1e-6 * t.Q_b
    # el BOG debe venir solo de Q_L_in + Q_b (+ Q_wi, nulo si U_V=0 o eta_w=1)
    assert np.isfinite(r["BOR"]) and r["BOR"] > 0


@pytest.mark.parametrize("mode", MODOS)
@pytest.mark.parametrize("fluid", FLUIDOS)
def test_balance_global(nuevo_tanque, fluid, mode):
    """(Q_L_in + Q_b + Q_wi + Q_pared,vapor) frente a BOG (h(T_techo) - h_L):
    residuo relativo < 1 % (criterio del curso). Además se comprueba que el residuo se
    calcula de verdad: Q_tot y Q_salida son positivos y consistentes con el residuo."""
    t = nuevo_tanque(fluid=fluid)
    r = t.solve_steady(mode)
    b = r["balance"]
    assert b["Q_tot_global"] > 0 and b["Q_salida_global"] > 0
    res = 100 * (b["Q_tot_global"] - b["Q_salida_global"]) / b["Q_tot_global"]
    assert res == pytest.approx(b["residuo_global"], rel=1e-9, abs=1e-12)
    assert abs(b["residuo_global"]) < 1.0, f"residuo_global = {b['residuo_global']:.3f} %"


@pytest.mark.parametrize("fluid", FLUIDOS)
def test_un_solo_flag(nuevo_tanque, fluid):
    """Activar una sola propiedad local (el resto promediado) da un BOR distinto de B,
    salvo que esa propiedad no varíe en z (rango/medio < 1e-6 en el perfil de C).
    'Distinto' = diferencia relativa > 1e-7, muy por encima del ruido de convergencia
    (tol 1e-9 K) y por debajo de los efectos físicos esperados."""
    t = nuevo_tanque(fluid=fluid)
    BOR_B = t.solve_steady("B")["BOR"]
    rC = t.solve_steady("C")  # perfil con todas locales: para saber si la propiedad varía
    flags = {"rho": "local_rho", "k": "local_k", "cp": "local_cp"}
    for prop, flag in flags.items():
        kw = dict(local_rho=False, local_k=False, local_cp=False)
        kw[flag] = True
        r = t.solve_steady("C", **kw)
        x = rC[prop]
        varia = (x.max() - x.min()) / np.mean(x) > 1e-6
        dif = abs(r["BOR"] - BOR_B) / BOR_B
        if varia:
            assert dif > 1e-7, f"flag {prop} no cambia el BOR (dif={dif:.2e}) pese a variar en z"
        else:
            assert dif < 1e-6, f"{prop} no varía en z pero el BOR cambia (dif={dif:.2e})"

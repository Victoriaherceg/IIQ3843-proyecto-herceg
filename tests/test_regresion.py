"""Tests de regresión y precisión del solver estacionario (orquestador).

Regla de oro del curso: con la feature apagada, el código nuevo reproduce el código base.
  1. Límite de consistencia: caso C con los tres flags en False == caso B.
  2. B (forma conservativa) == B escrito en la forma alfa de CryoEvap (código independiente).
  3. B es el estado estacionario del propio CryoEvap: Tank.sys_temperature(perfil B) ≈ 0.
  4. Precisión: el residuo discreto del balance del vapor baja con orden ≈ 1 (upwind) y el
     BOR es independiente de la malla.
Tanque: LH2_example.py (ver conftest). Amoníaco = mismo tanque (SUPUESTO).
"""
import math

import numpy as np
import pytest
from scipy.integrate import simpson
import CoolProp.CoolProp as CP

from cryoevap.storage_tanks import Tank

FLUIDOS = ["hydrogen", "ammonia"]


@pytest.mark.parametrize("fluid", FLUIDOS)
def test_limite_consistencia_C_sin_flags_igual_B(nuevo_tanque, fluid):
    t = nuevo_tanque(fluid=fluid)
    rB = t.solve_steady("B")
    rC0 = t.solve_steady("C", local_rho=False, local_k=False, local_cp=False)
    assert np.max(np.abs(rC0["T"] - rB["T"])) <= 1e-12
    assert rC0["BOR"] == pytest.approx(rB["BOR"], rel=1e-12)
    assert rC0["Q_VL"] == pytest.approx(rB["Q_VL"], rel=1e-12)


def _B_forma_alfa(t, tol=1e-10, max_iter=100):
    """Caso B resuelto de forma independiente, con la ecuación tal como la escribe
    CryoEvap (tank.py:178-201): 0 = α T'' − (v_z − v_int) T' + S/(ρ c_p)."""
    cg = t.cryogen
    n = len(t.z_grid)
    dz = (t.z_grid[1] - t.z_grid[0]) * t.l_V
    P = cg.P
    T = np.full(n, cg.T_sat + 1e-3)
    T[0] = cg.T_sat
    for _ in range(max_iter):
        Ts = T.copy()
        Ts[0] += 1e-3
        rho = simpson(CP.PropsSI("D", "P", P, "T", Ts, cg.name), x=t.z_grid)
        k = simpson(CP.PropsSI("L", "P", P, "T", Ts, cg.name), x=t.z_grid)
        cp = simpson(CP.PropsSI("C", "P", P, "T", Ts, cg.name), x=t.z_grid)
        cg.Tv_avg = simpson(T, x=t.z_grid)
        vz = t.v_z
        vint = vz * rho / cg.rho_L
        al = k / (rho * cp)
        c = 4 * t.U_V * t.d_o / t.d_i ** 2 * (1 - t.eta_w)
        M = np.zeros((n, n))
        b = np.zeros(n)
        M[0, 0] = 1.0
        b[0] = cg.T_sat
        for i in range(1, n - 1):
            M[i, i - 1] = al / dz ** 2 + (vz - vint) / dz
            M[i, i] = -2 * al / dz ** 2 - (vz - vint) / dz - c / (rho * cp)
            M[i, i + 1] = al / dz ** 2
            b[i] = -c * t.T_air / (rho * cp)
        M[-1, -1], M[-1, -2], M[-1, -3] = 1.0, -4 / 3, 1 / 3
        Tn = np.linalg.solve(M, b)
        if np.max(np.abs(Tn - T)) < tol:
            return Tn
        T = Tn
    raise AssertionError("la forma alfa independiente no convergió")


@pytest.mark.parametrize("fluid", FLUIDOS)
def test_B_igual_forma_alfa_de_cryoevap(nuevo_tanque, fluid):
    t = nuevo_tanque(fluid=fluid)
    rB = t.solve_steady("B")
    T_alfa = _B_forma_alfa(nuevo_tanque(fluid=fluid))
    assert np.max(np.abs(T_alfa - rB["T"])) <= 1e-6


@pytest.mark.parametrize("fluid", FLUIDOS)
def test_B_es_estacionario_de_cryoevap(nuevo_tanque, fluid):
    """Se evalúa el lado derecho REAL de CryoEvap (Tank.sys_temperature, sin modificar)
    en el perfil estacionario B: dT/dt debe ser ~0 en todos los nodos.
    Escala de referencia: α̅ ΔT / Δz² (tamaño típico de cada término)."""
    rB = nuevo_tanque(fluid=fluid).solve_steady("B")
    tk = nuevo_tanque(cls=Tank, fluid=fluid)
    tk.cryogen.T_V = rB["T"].copy()
    dTdt = tk.sys_temperature(0.0, rB["T"].copy())
    cg = tk.cryogen
    alfa = cg.k_V_avg / (cg.rho_V_avg * cg.cp_V_avg)
    dz = (tk.z_grid[1] - tk.z_grid[0]) * tk.l_V
    escala = alfa * (rB["T"][-1] - rB["T"][0]) / dz ** 2
    assert np.max(np.abs(dTdt)) / escala <= 1e-8


def _C_referencia(t, loc, tol=1e-11, max_iter=300):
    """Caso C resuelto de forma INDEPENDIENTE (numpy denso, CoolProp directo, sin
    PropEvaluator ni _ensamblar): forma conservativa
        0 = [k_{i+½}(T_{i+1}−T_i) − k_{i−½}(T_i−T_{i−1})]/Δz² − ρ_i c_{p,i}(v_i − v_int)(T_i − T_{i−1})/Δz
            + c (T_air − T_i),
    k en caras armónica, v_i = v_z ρ_sat/ρ_i y v_int = v_z ρ_sat/ρ_L si ρ es local; si no,
    v = v_z y v_int = v_z ρ̄/ρ_L (CryoEvap). Propiedades no locales = promedio Simpson."""
    cg = t.cryogen
    n = len(t.z_grid)
    dz = (t.z_grid[1] - t.z_grid[0]) * t.l_V
    P = cg.P
    T_sat = CP.PropsSI("T", "P", P, "Q", 1, cg.name)
    rho_sat = CP.PropsSI("D", "P", P, "Q", 1, cg.name)
    c = 4 * t.U_V * t.d_o / t.d_i ** 2 * (1 - t.eta_w)
    T = np.full(n, T_sat + 1e-3)
    T[0] = T_sat
    for _ in range(max_iter):
        Ts = T.copy()
        Ts[0] += 1e-3
        nodal = {p: CP.PropsSI(key, "P", P, "T", Ts, cg.name)
                 for p, key in (("rho", "D"), ("k", "L"), ("cp", "C"))}
        e = {p: nodal[p] if loc[p] else np.full(n, simpson(nodal[p], x=t.z_grid)) for p in nodal}
        cg.Tv_avg = simpson(T, x=t.z_grid)
        vz = t.v_z
        if loc["rho"]:
            v, vint = vz * rho_sat / e["rho"], vz * rho_sat / cg.rho_L
        else:
            v, vint = np.full(n, vz), vz * e["rho"][0] / cg.rho_L
        k = e["k"]
        kf = 2 * k[:-1] * k[1:] / (k[:-1] + k[1:])
        M = np.zeros((n, n))
        b = np.zeros(n)
        M[0, 0], b[0] = 1.0, T_sat
        for i in range(1, n - 1):
            a = e["rho"][i] * e["cp"][i] * (v[i] - vint)
            M[i, i + 1] = kf[i] / dz ** 2
            M[i, i - 1] = kf[i - 1] / dz ** 2 + a / dz
            M[i, i] = -(kf[i] + kf[i - 1]) / dz ** 2 - a / dz - c
            b[i] = -c * t.T_air
        M[-1, -1], M[-1, -2], M[-1, -3] = 1.0, -4 / 3, 1 / 3
        Tn = np.linalg.solve(M, b)
        if np.max(np.abs(Tn - T)) < tol:
            return Tn, nodal
        T = Tn
    raise AssertionError("la referencia independiente de C no convergió")


COMBOS = [dict(rho=True, k=True, cp=True), dict(rho=True, k=False, cp=False),
          dict(rho=False, k=True, cp=False), dict(rho=False, k=False, cp=True)]


@pytest.mark.parametrize("fluid", FLUIDOS)
@pytest.mark.parametrize("loc", COMBOS, ids=["todas", "solo_rho", "solo_k", "solo_cp"])
def test_C_igual_referencia_independiente(nuevo_tanque, fluid, loc):
    """T_V(z) de C (y de cada variante de una propiedad) coincide con la referencia
    independiente a 1e-10 K. Umbral elegido para detectar errores del orden del efecto
    físico (|T_C − T_B| ~ 1e-2 K) y menores: p. ej. k en caras aritmética en vez de
    armónica cambia T en 7e-10 K (H2) y 5e-8 K (NH3); v_int = 0 la cambia en ~1e-3 K."""
    r = nuevo_tanque(fluid=fluid).solve_steady(
        "C", local_rho=loc["rho"], local_k=loc["k"], local_cp=loc["cp"], tol=1e-11)
    assert r["converged"]
    T_ref, _ = _C_referencia(nuevo_tanque(fluid=fluid), loc)
    assert np.max(np.abs(r["T"] - T_ref)) <= 1e-10


@pytest.mark.parametrize("fluid", FLUIDOS)
def test_C_continuidad_flujo_masico(nuevo_tanque, fluid):
    """Con ρ local: ρ(z) v(z) = ρ_sat v_z en todos los nodos (flujo másico uniforme).
    v sale de la última iteración y ρ del perfil final; difieren en T por < tol = 1e-9 K,
    lo que da un desfase relativo ~1e-12 (medido 2,6e-12 en NH3). Umbral: 1e-9.
    Quitar la continuidad (v = v_z) da un error relativo ~1e-2 (ρ varía ~1-2 % en z)."""
    t = nuevo_tanque(fluid=fluid)
    r = t.solve_steady("C")
    rho_sat = CP.PropsSI("D", "P", t.cryogen.P, "Q", 1, fluid)
    np.testing.assert_allclose(r["eff"]["rho"] * r["v"], rho_sat * r["v_z"], rtol=1e-9)
    assert np.ptp(r["v"]) > 0      # v varía en z (no es v_z uniforme)


@pytest.mark.parametrize("fluid", FLUIDOS)
def test_C_Q_VL_independiente(nuevo_tanque, fluid):
    """Q_VL = k(T_sat + 1e-3 K) A_T (−3T₀ + 4T₁ − T₂)/(2Δz) con T y k de la referencia
    independiente (gradiente de 2º orden, como CryoEvap tank.py:246-253)."""
    t = nuevo_tanque(fluid=fluid)
    r = t.solve_steady("C", tol=1e-11)
    T_ref, nodal = _C_referencia(nuevo_tanque(fluid=fluid), dict(rho=True, k=True, cp=True))
    dz = (t.z_grid[1] - t.z_grid[0]) * t.l_V
    Q_ref = nodal["k"][0] * t.A_T * (-3 * T_ref[0] + 4 * T_ref[1] - T_ref[2]) / (2 * dz)
    assert r["Q_VL"] == pytest.approx(Q_ref, rel=1e-7)


@pytest.mark.slow
@pytest.mark.parametrize("fluid", FLUIDOS)
def test_balance_energia_vapor_C(nuevo_tanque, fluid):
    """Criterio FUERTE de conservación (normalizado por el calor que entra al vapor, no
    por el total del tanque): |Q_in − Q_VL − ṁ(h_techo − h_sat)| / Q_in < 1 % en el caso C,
    con ṁ = ρ_sat v_z A_T y v_int = 0 (el v_int de CryoEvap introduce un sesgo −ρ_V/ρ_L).
    El residuo restante es error de discretización O(Δz): se exige < 1 % con N = 161
    y que disminuya al refinar."""
    res = []
    for n in (161, 321):
        r = nuevo_tanque(fluid=fluid).solve_steady("C", n_nodes=n, vint_zero=True)
        res.append(abs(r["balance"]["residuo_fisico"]))
    assert res[0] < 1.0
    assert res[1] < res[0]


@pytest.mark.slow
@pytest.mark.parametrize("fluid", FLUIDOS)
@pytest.mark.parametrize("mode", ["B", "C"])
def test_convergencia_de_malla(nuevo_tanque, fluid, mode):
    """Residuo discreto del balance del vapor ~ O(Δz) (orden observado 0,8–1,2) y
    BOR independiente de la malla (variación < 0,1 % al duplicar nodos)."""
    nodos = [41, 81, 161, 321]
    res, bor = [], []
    for n in nodos:
        r = nuevo_tanque(fluid=fluid).solve_steady(mode, n_nodes=n)
        assert r["converged"]
        res.append(abs(r["balance"]["residuo_modelo"]))
        bor.append(r["BOR"])
    ordenes = [math.log2(res[i] / res[i + 1]) for i in range(len(nodos) - 1)]
    assert all(0.8 <= p <= 1.2 for p in ordenes), ordenes
    assert res[-1] < 1.0     # con malla fina el residuo discreto cumple < 1 %
    for i in range(len(nodos) - 1):
        assert abs(bor[i + 1] - bor[i]) / bor[i] * 100 < 0.1

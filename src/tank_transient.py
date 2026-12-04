"""Solver TRANSITORIO del vapor con propiedades locales (extiende CryoEvap).

Punto de partida para la entrega final (EPI), con el alcance transitorio que
pidió Min Yu. Reutiliza el motor de CryoEvap (`Tank.evaporate` / `sys_isobaric`)
pero sobrescribe `sys_temperature` con la forma conservativa y propiedades
locales — la misma discretización de `TankSteady`, pero devuelta como dT/dt
para `solve_ivp` en vez de resolver el sistema lineal estacionario.

Rigidez: con propiedades locales el sistema es RÍGIDO. Usar integrador IMPLÍCITO
(BDF por defecto). Medido en el prototipo: BDF ~1 s; RK45 ~37 s (80x más lento).

Uso (análogo a crear_tanque_amoniaco, pero con esta clase):
    from tank_transient import TankTransient
    t = TankTransient(d_i, d_o, V, LF)
    t.set_HeatTransProps(U, U, T_air, None, 0, eta_w=eta_w)
    cg = Cryogen(name="ammonia"); cg.set_coolprops(P)
    t.cryogen = cg; t.U_roof = 0
    t.z_grid = np.linspace(0, 1, n); t.time_interval = 3600
    t.configurar(mode="C")          # "B" promediadas, "C" locales
    sol = t.evaporar(t_f)           # BDF por defecto

PENDIENTE DE AFINAR (ver notas EPI):
  - Q_VL para el líquido usa k_V_avg (CryoEvap); en C debería usar k local[0].
  - Reconstrucción del BOG: adaptar Tank._reconstruct o calcularlo del balance.
  - Validación: comparar B contra el Tank transitorio original de CryoEvap,
    y verificar la conservación de masa/energía en el tiempo (< 1 %).
"""
import numpy as np
from scipy.integrate import solve_ivp, simpson

from cryoevap.storage_tanks import Tank
from properties import PropEvaluator


class TankTransient(Tank):
    """Tank con sys_temperature transitoria de propiedades locales (forma conservativa)."""

    def configurar(self, mode="C", local=("rho", "k", "cp"),
                   integrator="BDF", vint_zero=False):
        """mode: 'B' (promediadas) o 'C' (locales). local: cuáles son locales en C."""
        self.mode = mode
        self.local = set(local)
        self.integrator = integrator
        self.vint_zero = vint_zero
        self._ev = PropEvaluator(self.cryogen.name, self.cryogen.P)
        return self

    @staticmethod
    def _cara(k):
        """k en las caras i+1/2 por media armónica (n-1 valores)."""
        return 2.0 * k[:-1] * k[1:] / (k[:-1] + k[1:])

    def sys_temperature(self, t, y):
        """dT/dt del vapor: conducción conservativa + advección upwind + pared."""
        T = y
        cg = self.cryogen
        cg.Tv_avg = simpson(T, x=self.z_grid)
        cg.T_V = T
        pr = self._ev.evaluar(T)                       # rho, k, cp locales (CoolProp)
        cg.rho_V_avg = simpson(pr["rho"], x=self.z_grid)
        cg.k_V_avg = simpson(pr["k"], x=self.z_grid)
        cg.cp_V_avg = simpson(pr["cp"], x=self.z_grid)

        def eff(arr, name):                            # promedio (B) o local (C)
            if self.mode == "B" or name not in self.local:
                return np.full(len(T), simpson(arr, x=self.z_grid))
            return arr
        rho, k, cp = eff(pr["rho"], "rho"), eff(pr["k"], "k"), eff(pr["cp"], "cp")

        n = len(T)
        dz = (self.z_grid[1] - self.z_grid[0]) * self.l * (1 - self.LF)
        v_z = self.v_z
        if self.mode == "C" and "rho" in self.local:   # continuidad: rho v = rho_sat v_z
            v = v_z * cg.rho_V_sat / rho
            v_int = v_z * cg.rho_V_sat / cg.rho_L
        else:
            v = np.full(n, v_z)
            v_int = v_z * rho[0] / cg.rho_L
        if self.vint_zero:
            v_int = 0.0

        c = 4 * self.U_V * self.d_o / self.d_i ** 2 * (1 - self.eta_w)
        kf = self._cara(k)
        dT = np.zeros(n)
        cond = (kf[1:n-1] * (T[2:] - T[1:-1]) - kf[0:n-2] * (T[1:-1] - T[:-2])) / dz ** 2
        S_wall = c * (self.T_air - T[1:-1])
        adv = (v[1:-1] - v_int) * (T[1:-1] - T[:-2]) / dz
        dT[1:-1] = (cond + S_wall) / (rho[1:-1] * cp[1:-1]) - adv
        dT[0] = 0.0                                     # interfaz: T = T_sat
        dT[-1] = (4 * dT[-2] - dT[-3]) / 3             # techo: Neumann 2º orden
        return dT

    def evaporar(self, t_f, integrator=None):
        """Integra el sistema líquido+vapor en el tiempo con un método implícito."""
        cg = self.cryogen
        cg.T_V = cg.T_sat * np.ones(len(self.z_grid))
        t_eval = np.arange(0, t_f + 1, self.time_interval)
        IC = np.append(self.V * self.LF, cg.T_sat * np.ones(len(self.z_grid)))
        sol = solve_ivp(self.sys_isobaric, (0, t_f), IC, t_eval=t_eval,
                        method=integrator or self.integrator, atol=1e-6, rtol=1e-6)
        self.sol = sol
        return sol

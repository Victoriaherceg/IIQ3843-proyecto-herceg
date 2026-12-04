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
        self.LF_0 = self.LF                 # llenado inicial (evaporar lo restaura)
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
        self._k_int = self._k_interfaz(pr)             # k para Q_VL (ver Q_VL)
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
        if getattr(self, "roof_BC", "Neumann") != "Neumann" or self.U_roof != 0:
            raise NotImplementedError(
                "El solver transitorio solo implementa el techo Neumann. Con Robin, "
                "sys_temperature ignoraria la condicion y el balance de reconstruir "
                "perderia el aporte del techo (ver TankSteady._ensamblar/_balance).")
        self.LF = self.LF_0                             # sys_liq_volume muta LF: restaurar
        cg.T_V = cg.T_sat * np.ones(len(self.z_grid))
        self._k_int = None                              # se fija en sys_temperature
        self._tau_0 = self.tau                          # escala del transitorio inicial
        t_eval = np.arange(0, t_f + 1, self.time_interval)
        IC = np.append(self.V * self.LF_0, cg.T_sat * np.ones(len(self.z_grid)))
        sol = solve_ivp(self.sys_isobaric, (0, t_f), IC, t_eval=t_eval,
                        method=integrator or self.integrator, atol=1e-6, rtol=1e-6)
        self.sol = sol
        return sol

    # ------------------------------------------------------------------
    # Q_VL con k en la interfaz (modificación respecto de CryoEvap)
    # ------------------------------------------------------------------
    def _k_interfaz(self, props):
        """Conductividad para Q_VL: local del nodo 0 en el caso C con k local;
        promedio de Simpson en el caso B (= k_V_avg de CryoEvap)."""
        if self.mode == "C" and "k" in self.local:
            return float(props["k"][0])
        return float(simpson(props["k"], x=self.z_grid))

    def Q_VL(self, T_V):
        """Calor vapor -> líquido por la ley de Fourier en la interfaz.

        Sobrescribe el de ``Tank``, que SIEMPRE usa ``k_V_avg``. Con propiedades
        locales corresponde la conductividad del nodo 0: Q_VL es un flujo que
        ocurre EN la interfaz, y el promedio en z mezcla el vapor caliente del
        techo en un flujo que no lo ve.

        Igual que CryoEvap, usa la k de la última evaluación de
        ``sys_temperature`` (``self._k_int``) en vez de recalcularla: ``Q_VL`` se
        llama desde ``sys_liq_volume`` en cada evaluación del RHS, y recalcular
        duplicaría el costo de CoolProp. En el caso B esto reproduce exactamente
        el comportamiento del código original.
        """
        dz = (self.z_grid[1] - self.z_grid[0]) * self.l_V
        dTdz_i = (-3 * T_V[0] + 4 * T_V[1] - T_V[2]) / (2 * dz)
        k_int = getattr(self, "_k_int", None)
        if k_int is None:                               # primera evaluación del RHS
            k_int = self._k_interfaz(self._ev.evaluar(T_V))
        return k_int * self.A_T * dTdz_i

    # ------------------------------------------------------------------
    # Reconstrucción y verificación de conservación en el tiempo
    # ------------------------------------------------------------------
    def reconstruir(self):
        """Reconstruye Q_VL(t), BOG(t), BOR(t) y el balance de energía del vapor.

        Reemplaza a ``Tank._reconstruct``, que evalúa Q_VL con ``k_V_avg`` y no
        calcula ningún residuo de conservación.

        Balance de energía del vapor (volumen de control interfaz -> techo, que
        crece al evaporarse el líquido). A presión constante el potencial
        correcto es la entalpía:

            dH_V/dt = Q_in - Q_VL + B_L h_sat - BOG h_techo,
            H_V = A_T l_V Int rho(z) h(z) dz,
            Q_in = c A_T l_V Int (T_air - T) dz    (pared, fracción 1 - eta_w)

        ``residuo_energia`` [%] = 100 (RHS - dH_V/dt) / Q_in. Es el criterio
        FUERTE, análogo al ``residuo_fisico`` del estacionario.

        ``residuo_masa`` [%] se incluye por completitud, pero es casi
        TAUTOLÓGICO: CryoEvap define BOG precisamente como B_L - dm_V/dt, así que
        cerrar la masa no valida nada (misma situación que ``residuo_global`` en
        el estacionario).

        Nota: ``Tank.dydt`` impone dy/dt = 0 en t = 0, de modo que los residuos
        del primer instante no son significativos; ``max_residuo_energia`` los
        excluye.
        """
        if self.sol is None:
            raise RuntimeError("No hay solución: correr evaporar(t_f) primero")
        cg, z, sol = self.cryogen, self.z_grid, self.sol
        t, V_L, TT = sol.t, sol.y[0], sol.y[1:]
        nt = len(t)
        l_L = V_L / self.A_T
        l_V = self.l - l_L
        dH = cg.h_V - cg.h_L
        c = 4 * self.U_V * self.d_o / self.d_i ** 2 * (1 - self.eta_w)

        Q_VL = np.zeros(nt)
        Tv_avg = np.zeros(nt)
        rho_avg = np.zeros(nt)
        H_V = np.zeros(nt)
        Q_in = np.zeros(nt)
        h_techo = np.zeros(nt)
        for i in range(nt):
            T = TT[:, i]
            pr = self._ev.evaluar(T)
            h = self._ev.entalpia_perfil(T)
            dz = (z[1] - z[0]) * l_V[i]
            dTdz_i = (-3 * T[0] + 4 * T[1] - T[2]) / (2 * dz)
            Q_VL[i] = self._k_interfaz(pr) * self.A_T * dTdz_i
            Tv_avg[i] = simpson(T, x=z)
            rho_avg[i] = simpson(pr["rho"], x=z)
            H_V[i] = self.A_T * l_V[i] * simpson(pr["rho"] * h, x=z)
            Q_in[i] = c * self.A_T * l_V[i] * simpson(self.T_air - T, x=z)
            h_techo[i] = h[-1]

        Q_L = self.U_L * (np.pi * self.d_o * l_L) * (self.T_air - cg.T_sat)
        Q_V = self.U_V * (np.pi * self.d_o * l_V) * (self.T_air - Tv_avg)
        Q_Vw = Q_V * self.eta_w
        B_L = (self.Q_b + Q_L + Q_Vw + Q_VL) / dH          # evaporación en la interfaz

        m_V = rho_avg * (self.V - V_L)
        BOG = B_L + rho_avg * self.dydt(t, V_L) - (self.V - V_L) * self.dydt(t, rho_avg)
        BOR = BOG * 86400 / (cg.rho_L * V_L[0]) * 100      # %/día sobre el inventario inicial

        dH_V_dt = self.dydt(t, H_V)
        res_E = 100 * (Q_in - Q_VL + B_L * cg.h_V - BOG * h_techo - dH_V_dt) / Q_in
        res_m = 100 * (B_L - BOG - self.dydt(t, m_V)) / B_L

        # Mismo balance con el flujo masico QUE EL MODELO ADVECTA (rho_sat v_z A_T) en vez
        # del flujo fisico B_L. v_z de CryoEvap se construye SIN Q_VL, asi que ambos diferen
        # ~0.2 %; esta columna es la comparable 1:1 con el residuo_fisico del estacionario.
        mdot = cg.rho_V_sat * self.v_z * self.A_T
        res_E_mdot = 100 * (Q_in - Q_VL - mdot * (h_techo - cg.h_V) - dH_V_dt) / Q_in

        # El residuo de los primeros instantes NO es fiable: la condicion inicial es
        # uniforme en T_sat (res_E[0] degenera a Q_in/Q_in = 100 %) y dydt impone
        # dy/dt = 0 en t = 0. Ademas esos puntos NO convergen al refinar dt. La metrica
        # con significado es el residuo del tramo cuasi-estacionario (t > tau).
        tras_tau = t > getattr(self, "_tau_0", 0.0)
        if not tras_tau.any():
            tras_tau = t > t[0]

        self.data = dict(
            Time=t, V_L=V_L, T_V=TT, l_V=l_V, Tv_avg=Tv_avg, rho_V_avg=rho_avg,
            T_BOG=TT[-1, :], Q_VL=Q_VL, Q_L=Q_L, Q_V=Q_V, Q_Vw=Q_Vw, Q_b=self.Q_b,
            Q_in_vapor=Q_in, H_V=H_V, B_L=B_L, BOG=BOG, BOR=BOR,
            residuo_energia=res_E, residuo_masa=res_m, residuo_energia_mdot=res_E_mdot,
            tau=float(getattr(self, "_tau_0", np.nan)),
            max_residuo_energia=float(np.max(np.abs(res_E[tras_tau]))),
            residuo_energia_final=float(res_E[-1]),
            max_residuo_masa=float(np.max(np.abs(res_m[1:]))),
        )
        return self.data

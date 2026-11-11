"""Solver ESTACIONARIO del perfil T_V(z) del vapor (extiende CryoEvap por herencia).

Ecuación transitoria de CryoEvap (forma no conservativa, propiedades promedio):
    dT/dt = alpha T'' - (v_z - v_int) T' + S/(rho cp),   S = c (T_air - T),
    c = 4 U_V d_o (1-eta_w) / d_i^2.
Forma conservativa usada aquí (caso C; B es el caso de propiedades constantes):
    rho cp (v - v_int) dT/dz = d/dz( k dT/dz ) + S           (dT/dt = 0)
con v(z) = v_z rho_sat / rho(z) si rho es local (flujo másico uniforme), si no v = v_z.
Discretización: upwind hacia atrás en la advección (igual que CryoEvap), centrada
conservativa en la difusión con k en caras. Con propiedades congeladas el sistema es
LINEAL en T -> se resuelve con scipy.sparse y se itera por punto fijo.

Condiciones de borde: T[0] = T_sat. Techo:
  "Neumann": dT/dz = 0, 2º orden (3T_N - 4T_{N-1} + T_{N-2} = 0), igual al estacionario
             de CryoEvap (dT[-1] = (4 dT[-2] - dT[-3])/3).
  "Robin"  : k dT/dz|techo = U_roof (1-eta_w)(T_air - T_techo)  (forma dimensionalmente
             correcta; CryoEvap l.111/211 usa U*dz sin k en el término de T, lo que parece
             tener k mal ubicado).
"""
import warnings
import numpy as np
from scipy.integrate import simpson
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

from cryoevap.storage_tanks import Tank
from properties import PropEvaluator


class TankSteady(Tank):
    """Tank con solver estacionario por punto fijo del perfil de temperatura del vapor."""

    # ------------------------------------------------------------------ utilidades
    @staticmethod
    def _cara(k, tipo):
        """k en caras i+1/2 (n-1 valores) a partir de k nodal."""
        if tipo == "arithmetic":
            return 0.5 * (k[:-1] + k[1:])
        if tipo == "harmonic":
            return 2.0 * k[:-1] * k[1:] / (k[:-1] + k[1:])
        raise ValueError("k_face debe ser 'harmonic' o 'arithmetic'")

    def _propiedades_efectivas(self, mode, loc, props, rho_sat):
        """Arreglos nodales rho, k, cp según el caso.
        A: constantes de saturación (nodo 0); B: promedio Simpson en z; C: locales
        solo para las propiedades marcadas en ``loc`` (las demás, promedio)."""
        n = len(self.z_grid)
        out = {}
        for p in ("rho", "k", "cp"):
            if mode == "A":
                out[p] = np.full(n, props[p][0])
            elif mode == "B" or not loc[p]:
                out[p] = np.full(n, simpson(props[p], x=self.z_grid))
            else:
                out[p] = props[p].copy()
        return out

    def _ensamblar(self, T, eff, k_face, roof_BC, loc_rho, vint_zero=False):
        """Arma y resuelve el sistema lineal con propiedades congeladas. Devuelve T_nuevo
        y datos auxiliares (v_z, v(z), v_int, coef. advectivo A).

        vint_zero: si True, v_int = 0. v_z ya es la velocidad relativa a la interfaz
        (rho_sat v_z A_T = flujo evaporado), por lo que restar v_int cuenta dos veces el
        movimiento de la interfaz (sesgo ~ rho_V/rho_L en el balance). Por defecto False
        para reproducir CryoEvap; decisión abierta con el supervisor."""
        cg = self.cryogen
        n = len(self.z_grid)
        dz = (self.z_grid[1] - self.z_grid[0]) * self.l_V
        # v_z depende de Q_wi -> de Tv_avg (como en CryoEvap, se actualiza cada iteración)
        cg.Tv_avg = simpson(T, x=self.z_grid)
        v_z = self.v_z
        rho, k, cp = eff["rho"], eff["k"], eff["cp"]
        if loc_rho:   # continuidad: rho v = rho_sat v_z ; v_int = flujo másico / rho_L
            v = v_z * cg.rho_V_sat / rho
            v_int = v_z * cg.rho_V_sat / cg.rho_L
        else:         # idéntico a CryoEvap: v uniforme y v_int con rho_V_avg
            v = np.full(n, v_z)
            v_int = v_z * rho[0] / cg.rho_L   # rho[0] = rho_V_avg (constante) en este caso
        if vint_zero:
            v_int = 0.0
        A =rho * cp * (v - v_int)            # coef. advectivo [W/m^3/K * m] por nodo
        kf = self._cara(k, k_face)            # k en caras i+1/2
        c = 4 * self.U_V * self.d_o / self.d_i ** 2 * (1 - self.eta_w)

        M = lil_matrix((n, n))
        b = np.zeros(n)
        M[0, 0] = 1.0; b[0] = cg.T_sat        # interfaz
        for i in range(1, n - 1):
            kp, km = kf[i], kf[i - 1]
            M[i, i - 1] = -A[i] / dz - km / dz ** 2
            M[i, i] = A[i] / dz + (kp + km) / dz ** 2 + c
            M[i, i + 1] = -kp / dz ** 2
            b[i] = c * self.T_air
        if roof_BC == "Robin":
            Ur = self.U_roof * (1 - self.eta_w)
            M[n - 1, n - 1] = 3 * k[-1] / (2 * dz) + Ur
            M[n - 1, n - 2] = -4 * k[-1] / (2 * dz)
            M[n - 1, n - 3] = k[-1] / (2 * dz)
            b[n - 1] = Ur * self.T_air
        elif roof_BC == "Neumann":
            M[n - 1, n - 1] = 1.0; M[n - 1, n - 2] = -4 / 3; M[n - 1, n - 3] = 1 / 3
        else:
            raise ValueError("roof_BC debe ser 'Neumann' o 'Robin'")
        Tn = spsolve(M.tocsc(), b)
        return Tn, dict(v_z=v_z, v=v, v_int=v_int, A=A, c=c, dz=dz)

    # ------------------------------------------------------------------ solver
    def solve_steady(self, mode="C", local_rho=True, local_k=True, local_cp=True,
                     tol=1e-9, max_iter=200, relax=1.0, k_face="harmonic",
                     n_nodes=None, T0="sat", roof_BC=None, err_norm="inf",
                     err_type="abs", verbose=False, T0_eps=1e-3, vint_zero=False):
        """Perfil estacionario T_V(z) por punto fijo.

        mode: 'A' (const. de saturación), 'B' (promedio Simpson = CryoEvap), 'C' (locales;
        ``local_*`` eligen cuáles propiedades son locales, el resto promedio).
        T0: 'sat' (T_sat uniforme, nodos>0 desplazados T0_eps [K]), 'linear' (T_sat -> T_air) o arreglo.
        err_norm: 'inf' | 'l2'; err_type: 'abs' [K] | 'rel' (respecto a la norma de T_old).
        tol: 1e-9 por defecto (con 1e-12 el ruido de CoolProp/solver impide converger).
        vint_zero: anula v_int (ver ``_ensamblar``); por defecto False = CryoEvap.
        Devuelve dict con perfiles, propiedades, historial, fallos CoolProp, Q's, BOG, BOR
        y residuos del balance de energía del vapor (ver ``_balance``).
        """
        cg = self.cryogen
        roof_BC = roof_BC or self.roof_BC
        if n_nodes is not None:
            self.z_grid = np.linspace(0, 1, int(n_nodes))
        n = len(self.z_grid)
        loc = {"rho": local_rho, "k": local_k, "cp": local_cp}
        # mode="C" con los tres flags en False equivale a B (límite de consistencia).
        ev = PropEvaluator(cg.name, cg.P)
        if isinstance(T0, str):
            T = np.full(n, cg.T_sat) if T0 == "sat" else np.linspace(cg.T_sat, self.T_air, n)
            # CoolProp falla EXACTAMENTE en T_sat (punto bifásico): CryoEvap solo desplaza el
            # nodo 0, y sus nodos 1.. fallan en silencio en el IC uniforme. Aquí se desplazan.
            T[1:] = np.maximum(T[1:], cg.T_sat + T0_eps)
        else:
            T = np.array(T0, dtype=float)
        previo = None
        hist = []
        converged = False
        for it in range(1, max_iter + 1):
            props = ev.evaluar(T, previo)                     # a) propiedades por nodo
            previo = props
            eff = self._propiedades_efectivas(mode, loc, props, cg.rho_V_sat)   # b)
            # Propiedades promedio que CryoEvap guarda en el objeto cryogen (Q_VL, v_int)
            cg.rho_V_avg = simpson(props["rho"], x=self.z_grid)
            cg.k_V_avg = simpson(props["k"], x=self.z_grid)
            cg.cp_V_avg = simpson(props["cp"], x=self.z_grid)
            loc_rho = (mode == "C" and local_rho)
            Tn, aux = self._ensamblar(T, eff, k_face, roof_BC, loc_rho, vint_zero)   # c) + d)
            Tr = T + relax * (Tn - T)                          # e) relajación
            d = Tr - T
            nrm = np.max(np.abs(d)) if err_norm == "inf" else np.linalg.norm(d)
            if err_type == "rel":
                ref = np.max(np.abs(T)) if err_norm == "inf" else np.linalg.norm(T)
                nrm = nrm / ref
            hist.append(nrm)
            T = Tr
            if verbose:
                print(f"  it {it:3d} err={nrm:.3e}")
            if nrm < tol:
                converged = True
                break
        if not converged:
            warnings.warn(f"solve_steady no convergió en {max_iter} iteraciones (err={hist[-1]:.2e})")
        if any(ev.fallos.values()):
            warnings.warn(f"Fallos CoolProp acumulados: {ev.fallos}")

        # Propiedades finales en el perfil convergido (para reporte y Q_VL)
        props = ev.evaluar(T, previo)
        eff = self._propiedades_efectivas(mode, loc, props, cg.rho_V_sat)
        cg.Tv_avg = simpson(T, x=self.z_grid)
        # k en la interfaz para Q_VL: local (nodo 0) en C con k local y en A; promedio en B.
        # Ojo: Q_VL de B y C no es comparable 1:1 como efecto físico (distinta definición de k_int).
        if (mode == "C" and local_k) or mode == "A":
            k_int = props["k"][0]
        else:
            k_int = simpson(props["k"], x=self.z_grid)
        dz = aux["dz"]
        dTdz_i = (-3 * T[0] + 4 * T[1] - T[2]) / (2 * dz)
        Q_VL = k_int * self.A_T * dTdz_i
        Q_L_in, Q_b, Q_wi = self.Q_L_in, self.Q_b, self.Q_wi
        Q_Vw = Q_wi    # = U_V A_V eta_w (T_air - Tv_avg), igual que Q_Vw de CryoEvap
        dH = cg.h_V - cg.h_L
        BOG = (Q_b + Q_L_in + Q_VL + Q_Vw) / dH
        m_L = cg.rho_L * self.V * self.LF
        BOR = BOG * 86400 / m_L * 100
        bal = self._balance(T, eff, aux, Q_VL, ev, roof_BC)
        # Balance GLOBAL del tanque (criterio < 1 % del curso): calor que entra al sistema
        # = BOG * (h(T_techo) - h_L)  (el BOG sale como vapor a T_techo).
        Q_tot = Q_L_in + Q_b + Q_wi + bal["Q_in"]
        Q_sal = BOG * (ev.entalpia(T[-1]) - cg.h_L)
        bal["Q_tot_global"] = Q_tot
        bal["Q_salida_global"] = Q_sal
        bal["residuo_global"] = 100 * (Q_tot - Q_sal) / Q_tot
        return dict(mode=mode, local=dict(loc), z=self.z_grid * self.l_V, z_adim=self.z_grid.copy(),
                    T=T, rho=props["rho"], k=props["k"], cp=props["cp"], eff=eff,
                    n_iter=it, converged=converged, hist=np.array(hist),
                    fallos_coolprop=dict(ev.fallos), Q_VL=Q_VL, Q_L_in=Q_L_in, Q_b=Q_b,
                    Q_Vw=Q_Vw, BOG=BOG, BOR=BOR, v_z=aux["v_z"], v=aux["v"], v_int=aux["v_int"],
                    k_int=k_int, balance=bal)

    # ------------------------------------------------------------------ diagnóstico
    def _balance(self, T, eff, aux, Q_VL, ev, roof_BC):
        """Balance de energía del vapor (volumen de control interfaz -> techo), estacionario:

          Q_in  = c A_T * Int (T_air - T) dz_dim  [+ A_T U_roof (1-eta_w)(T_air - T_techo) si Robin]
          Q_out = Q_VL + mdot * (h(T_techo) - h_sat),   mdot = rho_V,sat v_z A_T
          residuo_fisico [%]  = 100 (Q_in - Q_out)/Q_in
        (h_sat = h_V a T_sat; h(T_techo) de CoolProp a P.) Mide si el modelo conserva
        energía con el flujo másico físico.

          residuo_modelo [%]  = 100 (Q_in - Q_VL - Q_adv)/Q_in,
          Q_adv = A_T sum_i rho_i cp_i (v_i - v_int)(T_i - T_{i-1})   (término advectivo
        discreto del propio modelo, incluye v_int). Mide el cierre de la discretización.
        La diferencia entre ambos es el efecto de v_int y de promediar rho*cp (en B).

        Interpretación (revisión 6-nov): residuo_modelo -> 0 como ~1/N (upwind de 1er orden);
        residuo_fisico NO -> 0 por sesgos heredados de CryoEvap: -rho_V,sat/rho_L (v_int) y
        rho_avg/rho_sat - 1 (solo B). El criterio de conservación del curso se evalúa con
        ``residuo_global`` (agregado en solve_steady).
        """
        cg = self.cryogen
        c, dz = aux["c"], aux["dz"]
        z = self.z_grid * self.l_V
        Q_wall = c * self.A_T * simpson(self.T_air - T, x=z)
        Q_roof = (self.A_T * self.U_roof * (1 - self.eta_w) * (self.T_air - T[-1])
                  if roof_BC == "Robin" else 0.0)
        Q_in = Q_wall + Q_roof
        mdot = cg.rho_V_sat * aux["v_z"] * self.A_T
        Q_sens = mdot * (ev.entalpia(T[-1]) - cg.h_V)
        Q_adv = self.A_T * np.sum(aux["A"][1:] * (T[1:] - T[:-1])) * 1.0
        # Sin calor hacia el vapor (Q_in = 0) el residuo relativo no está definido -> NaN
        pct = (lambda x: 100 * x / Q_in) if Q_in != 0 else (lambda x: np.nan)
        return dict(Q_in=Q_in, Q_wall=Q_wall, Q_roof=Q_roof, Q_VL=Q_VL, Q_sens=Q_sens,
                    Q_adv_modelo=Q_adv,
                    residuo_fisico=pct(Q_in - Q_VL - Q_sens),
                    residuo_modelo=pct(Q_in - Q_VL - Q_adv))

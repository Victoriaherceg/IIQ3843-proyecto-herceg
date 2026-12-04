"""Evaluación vectorizada de propiedades del vapor con CoolProp.

A diferencia de ``cryoevap.cryogens.Cryogen.update_*`` (que ante NaN/inf
retornan en silencio y conservan el valor anterior), aquí los fallos se
CUENTAN y se ADVIERTEN.
"""
import warnings
import numpy as np
import CoolProp.CoolProp as CP

# Clave interna -> salida de CoolProp
_CP_KEYS = {"rho": "D", "k": "L", "cp": "C"}


class PropEvaluator:
    """Evalúa rho, k, cp del vapor a presión P sobre un arreglo de T.

    Parameters
    ----------
    fluid : str   nombre CoolProp ('hydrogen', 'ammonia', ...)
    P : float     presión [Pa]
    shift0 : float
        Desplazamiento [K] sumado al nodo 0 (interfaz, T = T_sat) para evitar
        la no-convergencia de CoolProp en la línea de saturación; es el mismo
        truco de CryoEvap (1e-3 K).
    """

    # CoolProp rechaza (T, P) si |T - T_sat|/T_sat < 1e-6 ("within 1e-4 % of given p").
    # Los nodos dentro de esta banda se evalúan en T_sat + shift0, igual que el nodo 0.
    BANDA_SAT = 2e-6

    def __init__(self, fluid, P, shift0=1e-3):
        self.fluid, self.P, self.shift0 = fluid, P, shift0
        self.T_sat = float(CP.PropsSI("T", "P", P, "Q", 1, fluid))
        self.fallos = {"rho": 0, "k": 0, "cp": 0}   # contador acumulado de nodos NaN/inf
        self.ajustados_sat = 0   # nodos (además del 0) movidos a T_sat + shift0

    def _alejar_de_saturacion(self, T):
        """Copia de T con el nodo 0 y los nodos pegados a T_sat desplazados a T_sat + shift0.
        Fuera de la banda de saturación el resultado es idéntico al truco de CryoEvap."""
        Ts = np.array(T, dtype=float, copy=True)
        Ts[0] += self.shift0
        cerca = np.abs(Ts - self.T_sat) <= self.BANDA_SAT * self.T_sat
        cerca[0] = False
        if cerca.any():
            self.ajustados_sat += int(cerca.sum())
            Ts[cerca] = self.T_sat + self.shift0
        return Ts

    def evaluar(self, T, previo=None):
        """Devuelve dict {'rho','k','cp'} de arreglos con la forma de T.

        Los nodos no finitos se cuentan, se emite ``warnings.warn`` y se
        reemplazan por el valor de ``previo`` (dict) si existe; si no hay
        valor previo se lanza RuntimeError.
        """
        Ts = self._alejar_de_saturacion(T)
        out = {}
        for nombre, clave in _CP_KEYS.items():
            try:
                v = np.asarray(CP.PropsSI(clave, "P", self.P, "T", Ts, self.fluid), dtype=float)
            except ValueError:            # CoolProp lanza ValueError si falla todo el vector
                v = np.full_like(Ts, np.nan)
            malos = ~np.isfinite(v)
            if malos.any():
                self.fallos[nombre] += int(malos.sum())
                warnings.warn(f"CoolProp devolvió {int(malos.sum())} valores no finitos de "
                              f"'{nombre}' (T en [{Ts.min():.2f},{Ts.max():.2f}] K)")
                if previo is None:
                    raise RuntimeError("Fallo de CoolProp sin valor previo disponible")
                v = np.where(malos, previo[nombre], v)
            out[nombre] = v
        return out

    def entalpia(self, T):
        """Entalpía específica h(T,P) [J/kg] (para el diagnóstico de balance).
        Si T está en la banda de saturación se devuelve h del vapor saturado (Q = 1)."""
        T = float(T)
        if abs(T - self.T_sat) <= self.BANDA_SAT * self.T_sat:
            return float(CP.PropsSI("H", "P", self.P, "Q", 1, self.fluid))
        return float(CP.PropsSI("H", "P", self.P, "T", T, self.fluid))

    def entalpia_perfil(self, T):
        """h(T,P) [J/kg] sobre un perfil completo (para el balance transitorio).

        Versión vectorizada de ``entalpia``. Aplica el mismo desplazamiento de los
        nodos pegados a T_sat que ``evaluar``, pero sin alterar el contador
        ``ajustados_sat`` (este método es de diagnóstico, no de la integración).
        """
        n0 = self.ajustados_sat
        Ts = self._alejar_de_saturacion(T)
        self.ajustados_sat = n0
        h = np.asarray(CP.PropsSI("H", "P", self.P, "T", Ts, self.fluid), dtype=float)
        malos = ~np.isfinite(h)
        if malos.any():
            self.fallos["h"] = self.fallos.get("h", 0) + int(malos.sum())
            warnings.warn(f"CoolProp devolvió {int(malos.sum())} entalpías no finitas "
                          f"(T en [{Ts.min():.2f},{Ts.max():.2f}] K)")
        return h

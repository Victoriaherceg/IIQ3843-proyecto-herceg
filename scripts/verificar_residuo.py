"""Verificación del residuo de conservación del balance de energía del vapor.

Reproduce `residuo_fisico` para H2 en tres configuraciones, a varias mallas,
para ver si el residuo tiende a cero al refinar (sería error NUMÉRICO) o se
estanca en un valor fijo (sería inconsistencia del MODELO).

Correr desde la raíz del repo:
    ~/CryoEvap/.venv/bin/python scripts/verificar_residuo.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tests"))
from conftest import crear_tanque  # noqa: E402

DZS = [0.1, 0.05, 0.025, 0.0125, 0.00625]   # -> N = 41, 81, 161, 321, 641


def correr(titulo, **kw):
    print("\n" + titulo)
    print(f"{'N':>5} {'dz[m]':>9} {'residuo_fisico[%]':>18} {'residuo_global[%]':>18} {'iter':>5}")
    for dz in DZS:
        t = crear_tanque(fluid="hydrogen", dz=dz)
        r = t.solve_steady(**kw)
        N = len(t.z_grid)
        rf = r["balance"]["residuo_fisico"]
        rg = r["balance"]["residuo_global"]
        print(f"{N:>5} {dz:>9.5f} {rf:>18.4f} {rg:>18.4f} {r['n_iter']:>5}")


if __name__ == "__main__":
    print("=" * 74)
    print("VERIFICACION DEL RESIDUO DE CONSERVACION DEL VAPOR  (fluido: H2)")
    print("Si |residuo_fisico| -> 0 al subir N  => error numerico (discretizacion)")
    print("Si se estanca en un valor fijo       => inconsistencia del modelo")
    print("=" * 74)
    correr("CASO B  (CryoEvap tal cual: propiedades promediadas + v_int con rho_bar)",
           mode="B", vint_zero=False)
    correr("CASO B  sin sesgo de v_int (aisla SOLO el efecto del promedio de densidad)",
           mode="B", vint_zero=True)
    correr("CASO C  (propiedades locales + continuidad + v_int corregido)",
           mode="C", vint_zero=True)

"""Caso de amoniaco realista (terminal tipo Mejillones) y validacion del boil-off.

Reproduce el BOR para varios U y lo compara con el boil-off de diseno citado
(< 0.04 %/dia, Belapurkar). Los parametros y sus fuentes estan en
`crear_tanque_amoniaco` (tests/conftest.py).

Correr desde la raiz del repo:
    ~/CryoEvap/.venv/bin/python scripts/caso_amoniaco.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tests"))
from conftest import crear_tanque_amoniaco  # noqa: E402

if __name__ == "__main__":
    print("CASO AMONIACO REALISTA (terminal tipo Mejillones) - validacion del boil-off")
    print(f"{'U [W/m2K]':>10} {'BOR [%/dia]':>12} {'Q_VL [W]':>10}")
    for U in [0.10, 0.15, 0.20, 0.23, 0.25]:
        t = crear_tanque_amoniaco(U=U)
        r = t.solve_steady(mode="B")
        print(f"{U:>10.2f} {r['BOR']:>12.4f} {r['Q_VL']:>10.2f}")
    print("\nBenchmark industrial citado (Belapurkar): boil-off de diseno < 0.04 %/dia")

"""tab02: eps_BOR (C vs B) total y por propiedad local, malla fina N=1281; efecto de vint_zero;
sensibilidad de Q_VL a N; límite del while en mallas muy finas. PRELIMINAR; NH3 = SUPUESTO (tanque LH2)."""
import os, sys, warnings, csv
R = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path[:0] = [os.path.join(R, "tests"), os.path.join(R, "src")]
from conftest import crear_tanque
warnings.simplefilter("ignore")
N0 = 1281
rows = []
def run(fl, N, **kw):
    return crear_tanque(fluid=fl).solve_steady(n_nodes=N, **kw)
for fl in ("hydrogen", "ammonia"):
    for vz in (False, True):
        B = run(fl, N0, mode="B", vint_zero=vz)
        for nombre, fl_ in {"todas": (1, 1, 1), "rho": (1, 0, 0), "k": (0, 1, 0), "cp": (0, 0, 1)}.items():
            C = run(fl, N0, mode="C", vint_zero=vz, local_rho=bool(fl_[0]), local_k=bool(fl_[1]), local_cp=bool(fl_[2]))
            rows.append(dict(tipo="eps_BOR", fluido=fl, propiedad=nombre, vint_zero=vz, N=N0, BOR_B=B["BOR"],
                             BOR_C=C["BOR"], eps_BOR_pct=100 * (C["BOR"] - B["BOR"]) / B["BOR"],
                             Q_VL_B=B["Q_VL"], Q_VL_C=C["Q_VL"], conv=B["converged"] and C["converged"]))
for fl in ("hydrogen", "ammonia"):
    for N in (41, 161, 641, 1281, 5121, 10241):
        for mode in "BC":
            r = run(fl, N, mode=mode)
            rows.append(dict(tipo="Q_VL_vs_N", fluido=fl, propiedad=mode, vint_zero=False, N=N, BOR_B=r["BOR"],
                             Q_VL=r["Q_VL"], conv=r["converged"], n_iter=r["n_iter"]))
keys = list(rows[0]) + ["Q_VL", "n_iter"]
with open(f"{R}/results/tab02_epsilon_bor.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
for r in rows: print({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})

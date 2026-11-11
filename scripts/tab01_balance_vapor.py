"""tab01: balance de energía del vapor (criterio fuerte) para B y C, con y sin v_int (vint_zero).
residuo_fisico = 100 (Q_in - Q_VL - mdot (h_techo - h_sat))/Q_in, mdot = rho_V,sat v_z A_T.
PRELIMINAR. Tanque de LH2_example.py; para amoníaco es SUPUESTO."""
import os, sys, warnings, csv
R = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path[:0] = [os.path.join(R, "tests"), os.path.join(R, "src")]
from conftest import crear_tanque
os.makedirs(f"{R}/results", exist_ok=True)
warnings.simplefilter("ignore")
rows = []
for fl in ("hydrogen", "ammonia"):
    for vz in (False, True):
        for mode in "BC":
            for N in (41, 161, 321, 641):
                t = crear_tanque(fluid=fl)
                r = t.solve_steady(mode=mode, n_nodes=N, vint_zero=vz)
                b = r["balance"]
                rows.append(dict(fluido=fl, caso=mode, vint_zero=vz, N=N, n_iter=r["n_iter"],
                                 converged=r["converged"], BOR=r["BOR"], Q_VL=r["Q_VL"],
                                 residuo_fisico=b["residuo_fisico"], residuo_modelo=b["residuo_modelo"],
                                 residuo_global=b["residuo_global"]))
with open(f"{R}/results/tab01_balance_vapor.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("fluido caso vint_zero N iter res_fisico[%] res_modelo[%] res_global[%]")
for r in rows:
    print(r["fluido"], r["caso"], r["vint_zero"], r["N"], r["n_iter"], f'{r["residuo_fisico"]:.3f}',
          f'{r["residuo_modelo"]:.3f}', f'{r["residuo_global"]:.4f}')

"""fig05: convergencia de malla (N=41..641) para B y C. PRELIMINAR.
Tanque de LH2_example.py; con amoníaco es SUPUESTO."""
import os, sys, warnings
import numpy as np, csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path[:0] = [os.path.join(R, "tests"), os.path.join(R, "src")]
from conftest import crear_tanque
os.makedirs(f"{R}/results", exist_ok=True); os.makedirs(f"{R}/figs", exist_ok=True)
warnings.simplefilter("ignore")
NS = [41, 81, 161, 321, 641]
FL = {"hydrogen": "H$_2$", "ammonia": "NH$_3$ (SUPUESTO)"}
fig, ax = plt.subplots(1, 3, figsize=(12, 4))
ax1b = ax[1].twinx()
for fl in FL:
    rows = []
    for mode in "BC":
        for N in NS:
            t = crear_tanque(fluid=fl)
            r = t.solve_steady(mode=mode, n_nodes=N)
            b = r["balance"]
            rows.append(dict(fluido=fl, caso=mode, N=N, dz_m=t.l_V / (N - 1), BOR=r["BOR"], Q_VL=r["Q_VL"],
                             n_iter=r["n_iter"], residuo_modelo=b["residuo_modelo"],
                             residuo_fisico=b["residuo_fisico"], residuo_global=b["residuo_global"]))
    for mode in "BC":   # orden observado de BOR (Richardson, 3 mallas finas, razón 2)
        rr = [r for r in rows if r["caso"] == mode]; d = [r["BOR"] for r in rr]
        den, num = d[-2] - d[-3], d[-1] - d[-2]
        p = np.log2(abs(den / num)) if num != 0 and den != 0 else float("nan")
        for r in rr: r["orden_BOR"] = p
    with open(f"{R}/results/fig05_convergencia_{fl}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    df = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    ls = "-" if fl == "hydrogen" else "--"
    for mode, c in zip("BC", ["k", "C3"]):
        m = df["caso"] == mode; s = {k: v[m] for k, v in df.items()}
        ax[0].loglog(s["dz_m"], np.abs(s["residuo_modelo"]), ls, color=c, marker="o", ms=4, label=f"{mode}, {FL[fl]}")
        (ax[1] if fl == "hydrogen" else ax1b).plot(s["N"], s["BOR"], ls, color=c, marker="o", ms=4,
                                                  label=f"{mode}, {FL[fl]}")
        ax[2].loglog(s["dz_m"][:-1], np.abs(s["BOR"][:-1] / s["BOR"][-1] - 1), ls, color=c, marker="o", ms=4,
                     label=f"{mode}, {FL[fl]}")
    if fl == "hydrogen":
        m = df["caso"] == "C"; s = {k: v[m] for k, v in df.items()}
        ref = np.abs(s["residuo_modelo"][0]) * s["dz_m"] / s["dz_m"][0]
        ax[0].loglog(s["dz_m"], ref, ":", color="gray", label="pendiente 1")
ax[0].set_xlabel(r"$\Delta z$ [m]"); ax[0].set_ylabel(r"|residuo del modelo| [%]")
ax[0].set_title("Balance del vapor"); ax[0].legend(fontsize=7)
ax[1].set_xlabel("N [nodos]"); ax[1].set_xscale("log", base=2)
ax[1].set_ylabel(r"BOR H$_2$ [%/día] (líneas continuas)"); ax1b.set_ylabel(r"BOR NH$_3$ [%/día] (discontinuas)")
ax[1].set_title("BOR vs N (B y C se superponen)")
ax[1].legend(fontsize=7, loc="center left"); ax1b.legend(fontsize=7, loc="center right")
ax[2].set_xlabel(r"$\Delta z$ [m]"); ax[2].set_ylabel(r"|BOR(N)/BOR(641) $-$ 1|")
ax[2].set_title("Error de BOR vs malla más fina"); ax[2].legend(fontsize=7)
fig.text(0.5, 0.005, "PRELIMINAR. Tanque de LH2_example.py; para amoníaco es SUPUESTO.", ha="center", fontsize=8)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(f"{R}/figs/fig05_convergencia_malla.pdf"); fig.savefig(f"{R}/figs/fig05_convergencia_malla.png", dpi=300)

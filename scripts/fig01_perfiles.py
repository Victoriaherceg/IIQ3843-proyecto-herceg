"""fig01: perfiles T_V(z) (B y C) y propiedades locales vs promedio. PRELIMINAR.
Tanque de LH2_example.py; con amoníaco es SUPUESTO."""
import os, sys, warnings
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path[:0] = [os.path.join(R, "tests"), os.path.join(R, "src")]
from conftest import crear_tanque
os.makedirs(f"{R}/results", exist_ok=True); os.makedirs(f"{R}/figs", exist_ok=True)
warnings.simplefilter("ignore")
FL = {"hydrogen": "Hidrógeno (LH$_2$)", "ammonia": "Amoníaco (tanque SUPUESTO = LH$_2$)"}
fig, ax = plt.subplots(4, 2, figsize=(9, 9), sharex="col")
for j, fl in enumerate(FL):
    rB = crear_tanque(fluid=fl).solve_steady(mode="B")
    rC = crear_tanque(fluid=fl).solve_steady(mode="C")
    z = rC["z"]
    cols = dict(z_m=z, T_B_K=rB["T"], T_C_K=rC["T"], rho_C=rC["rho"], k_C=rC["k"], cp_C=rC["cp"],
                rho_B_prom=np.full_like(z, np.ravel(rB["eff"]["rho"])[0]), k_B_prom=np.full_like(z, np.ravel(rB["eff"]["k"])[0]),
                cp_B_prom=np.full_like(z, np.ravel(rB["eff"]["cp"])[0]))
    np.savetxt(f"{R}/results/fig01_perfiles_{fl}.csv", np.column_stack(list(cols.values())), delimiter=",",
               header=",".join(cols), comments="")
    ax[0, j].plot(z, rB["T"], "k--", label="B (propiedades promediadas)")
    ax[0, j].plot(z, rC["T"], "C3-", label="C (propiedades locales)")
    ax[0, j].set_ylabel(r"$T_V$ [K]"); ax[0, j].set_title(FL[fl]); ax[0, j].legend(fontsize=8)
    for i, (key, lab) in enumerate([("rho", r"$\rho_V$ [kg/m$^3$]"), ("k", r"$k_V$ [W/m/K]"), ("cp", r"$c_{p,V}$ [J/kg/K]")], 1):
        ax[i, j].plot(z, rC[key], "C3-", label="C (local)")
        ax[i, j].axhline(np.ravel(rB["eff"][key])[0], color="k", ls="--", label="B (promedio)")
        ax[i, j].set_ylabel(lab); ax[i, j].legend(fontsize=8)
    ax[3, j].set_xlabel("z desde la interfaz [m]")
fig.text(0.5, 0.005, "PRELIMINAR. Tanque de LH2_example.py (V=2033 m$^3$, LF=0,9); para amoníaco es SUPUESTO.",
         ha="center", fontsize=8)
fig.tight_layout(rect=(0, 0.02, 1, 1))
fig.savefig(f"{R}/figs/fig01_perfiles.pdf"); fig.savefig(f"{R}/figs/fig01_perfiles.png", dpi=300)

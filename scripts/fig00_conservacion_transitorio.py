"""fig00 (figura principal del README): conservación de energía del vapor en el
transitorio, caso base (B) vs caso nuevo (C), al refinar la malla.

Resultado: el caso base NO converge (satura en el sesgo que predice el
promediado de la densidad), mientras que el caso con propiedades locales sí.

Métrica: residuo del balance de energía del vapor en el tramo cuasi-estacionario
(t > tau). No se usa el máximo sobre todo el tiempo porque lo domina la capa
inicial, que no converge al refinar el paso de tiempo.

Correr desde la raíz del repo (~3 min):
    python3 scripts/fig00_conservacion_transitorio.py
"""
import csv
import os
import sys
import warnings

import matplotlib
import numpy as np
from scipy.integrate import simpson

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

R = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path[:0] = [os.path.join(R, "tests"), os.path.join(R, "src")]
from conftest import crear_tanque_amoniaco  # noqa: E402
from tank_transient import TankTransient  # noqa: E402

os.makedirs(f"{R}/results", exist_ok=True)
os.makedirs(f"{R}/figs", exist_ok=True)
warnings.simplefilter("ignore")

DZ = [0.05, 0.025, 0.0125, 0.00625]
T_F = 2 * 86400                      # 2 días: cubre el transitorio (tau ~ 28 h)
CASOS = [("B", False, "Caso base (B): propiedades promediadas", "k", "-", "o"),
         ("C", False, "Caso nuevo (C): propiedades locales", "C3", "-", "s"),
         ("C", True, "Caso C sin el sesgo de $v_{int}$", "C0", "--", "^")]

rows, series = [], []
for mode, vz, etiqueta, color, ls, mk in CASOS:
    res, nn = [], []
    for dz in DZ:
        t = crear_tanque_amoniaco(cls=TankTransient, dz=dz).configurar(mode=mode, vint_zero=vz)
        t.evaporar(T_F)
        d = t.reconstruir()
        res.append(d["residuo_energia_final"])
        nn.append(len(t.z_grid))
        rows.append(dict(caso=mode, vint_zero=vz, dz_m=dz, n_nodos=len(t.z_grid),
                         residuo_energia_pct=d["residuo_energia_final"],
                         max_residuo_tras_tau_pct=d["max_residuo_energia"],
                         BOR_pct_dia=d["BOR"][-1], Q_VL_W=d["Q_VL"][-1], tau_h=d["tau"] / 3600))
    series.append((np.array(res), np.array(nn), etiqueta, color, ls, mk))

# Sesgo que predice el promediado de la densidad en el caso B: rho_medio/rho_sat - 1
t = crear_tanque_amoniaco(cls=TankTransient, dz=DZ[-1]).configurar(mode="B")
t.evaporar(T_F)
T_fin = t.sol.y[1:, -1]
rho = t._ev.evaluar(T_fin)["rho"]
sesgo = 100 * (simpson(rho, x=t.z_grid) / t.cryogen.rho_V_sat - 1)

with open(f"{R}/results/fig00_conservacion_transitorio.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

fig, ax = plt.subplots(figsize=(7.4, 4.8))

ax.axhspan(-1, 1, color="0.92", zorder=0)
ax.axhline(0, color="0.45", lw=0.9, zorder=1)
ax.axhline(sesgo, color="k", lw=1.1, ls="-.", alpha=0.65, zorder=1)

for res, nn, etiqueta, color, ls, mk in series:
    ax.plot(DZ, res, ls, color=color, marker=mk, ms=6.5, lw=1.9, label=etiqueta, zorder=3)

ax.set_xscale("log")
ax.set_xticks(DZ)
ax.set_xticklabels([f"{d:g}".replace(".", ",") for d in DZ])
ax.minorticks_off()
ax.invert_xaxis()
ax.set_xlim(DZ[0] * 1.45, DZ[-1] * 0.72)
ax.set_ylim(sesgo - 0.35, 1.75)

ax.text(DZ[0] * 1.38, 0.0, "conserva\n(|residuo| < 1 %)", fontsize=8.5, color="0.35",
        va="center", ha="left")
ax.text(DZ[0] * 1.38, sesgo + 0.10,
        r"sesgo predicho por el promediado de $\rho$:  $\bar{\rho}_V/\rho_{V,sat}-1$ = "
        + f"{sesgo:.2f} %".replace(".", ","), fontsize=8.5, color="0.2", ha="left", va="bottom")

ax.set_xlabel(r"paso de malla  $\Delta z$  [m]  —  malla más fina hacia la derecha")
ax.set_ylabel("residuo del balance de\nenergía del vapor  [%]")
ax.set_title("Al refinar la malla, el caso base se aleja de la conservación\n"
             "y el caso con propiedades locales converge", fontsize=11.5)
ax.grid(True, axis="y", alpha=0.25, zorder=0)
ax.legend(fontsize=9, loc="upper right", framealpha=0.95)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"{R}/figs/fig00_conservacion_transitorio.{ext}", dpi=300)

print(f"{'caso':>6} {'vint0':>6} {'dz':>8} {'n':>5} {'residuo %':>11} {'BOR %/dia':>11}")
for r in rows:
    print(f"{r['caso']:>6} {str(r['vint_zero']):>6} {r['dz_m']:>8.5f} {r['n_nodos']:>5} "
          f"{r['residuo_energia_pct']:>11.4f} {r['BOR_pct_dia']:>11.6f}")
print(f"\nSesgo predicho para B (rho_medio/rho_sat - 1): {sesgo:.4f} %")

"""Diagnóstico antiguo del solver estacionario TankSteady (LH2 de CryoEvap/tests/LH2_example.py).

No es un test de pytest: es un script que imprime convergencia, consistencia B/C, balance,
malla y la comparación con el transiente de CryoEvap. Los tests están en tests/.

Uso:  python scripts/diagnostico_steady.py [--fluid hydrogen|ammonia] [--LF 0.9] [--t_trans_h 6]
Parámetros del tanque = los de LH2_example.py (para amoníaco: SUPUESTO, mismas dimensiones/U/T_air).
"""
import sys, os, argparse, warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from tank_steady import TankSteady
from cryoevap.storage_tanks import Tank
from cryoevap.cryogens import Cryogen

ap = argparse.ArgumentParser()
ap.add_argument("--fluid", default="hydrogen")
ap.add_argument("--LF", type=float, default=0.9)
ap.add_argument("--t_trans_h", type=float, default=6.0)
args = ap.parse_args()

# --- Parámetros de LH2_example.py (mismos valores) ---
d_i, d_o, T_air = 8, 8.4, 293.15
U_L = U_V = 3.73e-3
Q_b, V_tank, P, Q_roof, eta_w = 100, 2033, 101325, 0, 0.8


def nuevo(cls):
    """Crea un tanque (TankSteady o Tank) con la configuración de LH2_example.py."""
    t = cls(d_i, d_o, V_tank, args.LF)
    t.set_HeatTransProps(U_L, U_V, T_air, Q_b, Q_roof, eta_w=eta_w)
    cg = Cryogen(name=args.fluid); cg.set_coolprops(P)
    t.cryogen = cg
    t.U_roof = 0
    return t


def malla(t, dz=0.1):
    n = 1 + int(round(t.l_V / dz))
    t.z_grid = np.linspace(0, 1, n)
    return n

ts = nuevo(TankSteady)
n0 = malla(ts)
print(f"Fluido {args.fluid}, LF={args.LF}, l_V={ts.l_V:.3f} m, nodos={n0}")

# (i) convergencia B y C
rB = ts.solve_steady("B")
rC = ts.solve_steady("C")
print("\n(i) Convergencia")
for r in (rB, rC):
    print(f"  {r['mode']}: n_iter={r['n_iter']} conv={r['converged']} err_final={r['hist'][-1]:.2e} "
          f"fallos CoolProp={r['fallos_coolprop']}")
    print(f"     T_top={r['T'][-1]:.4f} K  Q_VL={r['Q_VL']:.4f} W  BOG={r['BOG']*3600:.5f} kg/h  BOR={r['BOR']:.6f} %/dia")

# (ii) C con flags False == B ; ademas B independiente en forma no conservativa (alpha)
rC0 = ts.solve_steady("C", local_rho=False, local_k=False, local_cp=False)
print("\n(ii) C(flags False) vs B")
print(f"  max|T_C0 - T_B| = {np.max(np.abs(rC0['T']-rB['T'])):.3e} K ; |dBOR|={abs(rC0['BOR']-rB['BOR']):.3e}")

# B independiente: forma alpha (CryoEvap) resuelta con fsolve-like punto fijo y numpy denso
def B_independiente(t, iters=50):
    cg = t.cryogen; n = len(t.z_grid); dz = (t.z_grid[1]-t.z_grid[0])*t.l_V
    from scipy.integrate import simpson
    import CoolProp.CoolProp as CP
    T = np.full(n, cg.T_sat + 1e-3); T[0] = cg.T_sat
    for _ in range(iters):
        Ts = T.copy(); Ts[0] += 1e-3
        rho = simpson(CP.PropsSI('D','P',P,'T',Ts,cg.name), x=t.z_grid)
        k = simpson(CP.PropsSI('L','P',P,'T',Ts,cg.name), x=t.z_grid)
        cp = simpson(CP.PropsSI('C','P',P,'T',Ts,cg.name), x=t.z_grid)
        cg.Tv_avg = simpson(T, x=t.z_grid)
        vz = t.v_z; vint = vz*rho/cg.rho_L; al = k/(rho*cp)
        S = 4*t.U_V*t.d_o/t.d_i**2*(1-t.eta_w)
        M = np.zeros((n, n)); b = np.zeros(n); M[0,0] = 1; b[0] = cg.T_sat
        for i in range(1, n-1):
            M[i,i-1] = al/dz**2 + (vz-vint)/dz
            M[i,i] = -2*al/dz**2 - (vz-vint)/dz - S/(rho*cp)
            M[i,i+1] = al/dz**2
            b[i] = -S*t.T_air/(rho*cp)
        M[-1,-1] = 1; M[-1,-2] = -4/3; M[-1,-3] = 1/3
        Tn = np.linalg.solve(M, b)
        if np.max(np.abs(Tn-T)) < 1e-9: T = Tn; break
        T = Tn
    return T
Tind = B_independiente(ts)
print(f"  max|T_B(conservativo) - T_B(forma alpha de CryoEvap)| = {np.max(np.abs(Tind-rB['T'])):.3e} K")

# (iii) residuo de balance
print("\n(iii) Balance de energia del vapor")
for r in (rB, rC):
    b = r["balance"]
    print(f"  {r['mode']}: Q_in={b['Q_in']:.4f} W Q_VL={b['Q_VL']:.4f} W Q_sens={b['Q_sens']:.4f} W "
          f"Q_adv_modelo={b['Q_adv_modelo']:.4f} W -> residuo_fisico={b['residuo_fisico']:.3f} % "
          f"residuo_modelo={b['residuo_modelo']:.3f} %")

# (iv) malla
print("\n(iv) Independencia de malla (BOR %/dia)")
print("   nodos   BOR_B        BOR_C        eps_BOR[%]   T_top_B   T_top_C")
for nn in (50, 100, 200, 400):
    a = ts.solve_steady("B", n_nodes=nn); c = ts.solve_steady("C", n_nodes=nn)
    print(f"  {nn:5d}  {a['BOR']:.8f}  {c['BOR']:.8f}  {100*(c['BOR']-a['BOR'])/a['BOR']:+.5f}  {a['T'][-1]:.4f}  {c['T'][-1]:.4f}")
malla(ts)

# variantes de una propiedad (atribucion preliminar) y caso A
print("\nAtribucion preliminar (malla base):")
for nombre, kw in [("A", dict(mode="A")), ("solo rho", dict(local_rho=True, local_k=False, local_cp=False)),
                   ("solo k", dict(local_rho=False, local_k=True, local_cp=False)),
                   ("solo cp", dict(local_rho=False, local_k=False, local_cp=True))]:
    r = ts.solve_steady(**({"mode": "C"} | kw))
    print(f"  {nombre:9s} BOR={r['BOR']:.8f}  eps_vs_B={100*(r['BOR']-rB['BOR'])/rB['BOR']:+.5f} %  res_fis={r['balance']['residuo_fisico']:.3f} %")

# (v) transiente CryoEvap vs estacionario B
print(f"\n(v) Transiente CryoEvap hasta {args.t_trans_h} h vs estacionario B")
tt = nuevo(Tank); malla(tt)
tt.time_interval = 600
tt.cryogen.T_V = tt.cryogen.T_sat
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    tt.evaporate(args.t_trans_h * 3600)
Tf = tt.sol.y[1:, -1]
BOGf = tt.data["BOG"][-1]; BLf = tt.data["B_L"][-1]
tst = ts.solve_steady("B")
print(f"  tau (2 l_V/v_z) = {tt.tau/3600:.2f} h")
print(f"  T_top transiente={Tf[-1]:.4f} K, estacionario B={tst['T'][-1]:.4f} K ; max|dT|={np.max(np.abs(Tf-tst['T'])):.4f} K")
print(f"  Q_VL transiente={tt.data['Q_VL'][-1]:.4f} W, estacionario B={tst['Q_VL']:.4f} W")
print(f"  B_L transiente={BLf*3600:.5f} kg/h, BOG (reconstruido) transiente={BOGf*3600:.5f} kg/h, BOG estacionario B={tst['BOG']*3600:.5f} kg/h")
print(f"  dif. relativa BOG_trans vs BOG_est_B = {100*(BOGf-tst['BOG'])/tst['BOG']:+.4f} %")
for th in (1, 3, 6):
    i = np.argmin(np.abs(tt.sol.t - th*3600))
    if tt.sol.t[i] <= args.t_trans_h*3600+1:
        print(f"    t={tt.sol.t[i]/3600:.2f} h: T_top={tt.sol.y[-1,i]:.3f} K, B_L={tt.data['B_L'][i]*3600:.5f} kg/h")

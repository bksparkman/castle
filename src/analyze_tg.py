"""Stage 6 validation: Taylor-Green vortex kinetic-energy decay.

Reads the KE histories written by fvm_solver (probflag=4):
    tg_ke_inv.dat   ivisc=0  (numerical dissipation baseline)
    tg_ke_ns.dat    ivisc=2  (full Navier-Stokes)
    tg_ke_tlns.dat  ivisc=1  (thin-layer)

Exact incompressible rates for nu = mu0/r0, k = pi/Lx:
    full NS    : d(ln KE)/dt = -4 nu k^2
    thin-layer : d(ln KE)/dt = -(14/3) nu k^2
(the thin-layer operator gives  du/dt = nu*(4/3 u_xx + u_yy)  which on
the TG mode decays at (7/3) nu k^2 per velocity, 14/3 for KE).

The measured rates include the scheme's numerical dissipation; the
inviscid run measures that alone, so (viscous - inviscid) rate is the
clean physical-dissipation estimate.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

NU = 2.0          # mu0 / r0
K = 1.0           # pi / Lx
R_NS_EXACT = 4.0 * NU * K**2          # 8.0
R_TL_EXACT = 14.0 / 3.0 * NU * K**2   # 9.333...


def load(fname):
    d = np.loadtxt(fname)
    return d[:, 0], d[:, 1]


def fit_rate(t, ke, t0, t1):
    m = (t >= t0) & (t <= t1)
    p = np.polyfit(t[m], np.log(ke[m]), 1)
    return -p[0]


cases = {
    "inviscid": "tg_ke_inv.dat",
    "full NS": "tg_ke_ns.dat",
    "thin-layer": "tg_ke_tlns.dat",
}
data = {name: load(f) for name, f in cases.items()}

print(f"{'case':<12} {'KE(T)/KE(0)':>12} {'rate(all)':>10} "
      f"{'rate(early)':>11} {'rate(late)':>10}")
rates = {}
for name, (t, ke) in data.items():
    T = t[-1]
    rates[name] = {
        "all": fit_rate(t, ke, 0.0, T),
        "early": fit_rate(t, ke, 0.0, 0.25 * T),
        "late": fit_rate(t, ke, 0.5 * T, T),
    }
    print(f"{name:<12} {ke[-1]/ke[0]:>12.5f} {rates[name]['all']:>10.4f} "
          f"{rates[name]['early']:>11.4f} {rates[name]['late']:>10.4f}")

r_num = rates["inviscid"]["all"]
print(f"\nnumerical-dissipation baseline rate : {r_num:.4f}  "
      f"({100*r_num/R_NS_EXACT:.1f}% of physical NS rate)")
for name, exact in (("full NS", R_NS_EXACT), ("thin-layer", R_TL_EXACT)):
    r = rates[name]["all"] - r_num
    print(f"{name:<12}: measured-baseline = {r:.4f}  vs exact {exact:.4f}  "
          f"(error {100*(r-exact)/exact:+.2f}%)")
r_ratio = ((rates["thin-layer"]["all"] - r_num)
           / (rates["full NS"]["all"] - r_num))
print(f"thin-layer / full-NS rate ratio     : {r_ratio:.4f}  vs exact 7/6 = {7/6:.4f}")

fig, ax = plt.subplots(figsize=(7.2, 5.0))
t = data["full NS"][0]
ke0 = data["full NS"][1][0]
ax.semilogy(t, np.exp(-R_NS_EXACT * t), "k-", lw=1,
            label=r"exact NS: $e^{-4\nu k^2 t}$")
ax.semilogy(t, np.exp(-R_TL_EXACT * t), "k--", lw=1,
            label=r"exact TL: $e^{-\frac{14}{3}\nu k^2 t}$")
styles = {"inviscid": "C2", "full NS": "C0", "thin-layer": "C1"}
for name, (tt, ke) in data.items():
    s = slice(None, None, 50)
    ax.semilogy(tt[s], ke[s] / ke[0], styles[name], lw=1.8, label=name)
ax.set_xlabel("t [s]")
ax.set_ylabel("KE(t) / KE(0)")
ax.set_title("Taylor-Green vortex, 64x64, M=0.1, nu=2")
ax.legend()
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()
fig.savefig("tg_ke.png", dpi=130)
print("\nwrote tg_ke.png")

"""Phase 3 Session 4: 3D Sod validation plots.
Compares the pure-2D baseline, the degenerate-3D (Nz=1) extrusion, and the
genuinely-3D (Nz=4) run against the exact Riemann solution, and shows the
small documented 2D-vs-degenerate-3D discrepancy (extra z-boundary-face
acoustic CFL term -> slightly different dt history over 686 steps).

Expects to be run from src/ with the companion run_* directories present:
  run_deg2d/sod_profile.dat       (2D baseline,        400x1)
  run_deg3d/sod_profile3d.dat     (degenerate 3D,      400x1x1)
  run_sod3d/sod_profile3d.dat     (genuinely 3D,       400x1x4)
2D columns:  x rho_num rho_ex u_num u_ex P_num P_ex v_trans
3D columns:  x rho_num rho_ex u_num u_ex P_num P_ex v_trans w_trans
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p2d  = np.loadtxt("run_deg2d/sod_profile.dat", skiprows=1)
pdeg = np.loadtxt("run_deg3d/sod_profile3d.dat", skiprows=1)
p3d  = np.loadtxt("run_sod3d/sod_profile3d.dat", skiprows=1)

o2 = np.argsort(p2d[:, 0]);  pdeg_o = pdeg[np.argsort(pdeg[:, 0])];  p3d_o = p3d[np.argsort(p3d[:, 0])]
p2d = p2d[o2]

# --- profile comparison: rho, u, P ---
fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), sharex=True)
labels = ["rho", "u", "P"]
cols = [(1, 2), (3, 4), (5, 6)]  # (num, exact) column pairs, same in 2D/3D layout
for ax, (cnum, cex), name in zip(axes, cols, labels):
    ax.plot(p2d[:, 0], p2d[:, cex], "k-", lw=1.2, label="exact")
    ax.plot(p2d[:, 0], p2d[:, cnum], "C0.", ms=2.5, label="2D baseline")
    ax.plot(pdeg_o[:, 0], pdeg_o[:, cnum], "C1.", ms=1.5, label="3D degenerate (Nz=1)")
    ax.plot(p3d_o[:, 0], p3d_o[:, cnum], "C2x", ms=2.5, mew=0.6, label="3D genuine (Nz=4)")
    ax.set_title(f"Sod {name}, t=0.2")
    ax.set_xlabel("x")
axes[0].set_ylabel("value")
axes[0].legend(fontsize=8)
fig.tight_layout()
fig.savefig("sod3d_profiles.png", dpi=130)

# --- 2D vs degenerate-3D discrepancy (the documented small CFL-history effect) ---
fig, axes = plt.subplots(1, 3, figsize=(15, 4.0))
for ax, (cnum, _), name in zip(axes, cols, labels):
    diff = pdeg_o[:, cnum] - p2d[:, cnum]
    ax.plot(p2d[:, 0], diff, "C3-", lw=0.8)
    ax.axhline(0, color="k", lw=0.5)
    ax.set_title(f"3D(deg) - 2D, {name}")
    ax.set_xlabel("x")
fig.tight_layout()
fig.savefig("sod3d_vs_2d_diff.png", dpi=130)

print("Direct 2D vs degenerate-3D solution comparison (686 steps, t=0.2):")
for name, (cnum, _) in zip(labels, cols):
    diff = np.abs(pdeg_o[:, cnum] - p2d[:, cnum])
    print(f"  {name}: L1={diff.mean():.4e}  Linf={diff.max():.4e}")

print("\nGenuinely-3D (Nz=4) transverse velocity (should be ~0):")
print(f"  max|v,w| = {max(p3d_o[:,7].max(), p3d_o[:,8].max()):.3e}")

print("\nplots: sod3d_profiles.png, sod3d_vs_2d_diff.png")

"""Stage 3 Sod validation: rotated-vs-unrotated cell-by-cell diff + profile plots.
Profile columns: x_axial rho_num rho_ex u_num u_ex P_num P_ex v_trans"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p1d = np.loadtxt("sod_profile_1d.dat")
p2d = np.loadtxt("sod_profile_2d.dat")
prt = np.loadtxt("sod_profile_rot.dat")

# --- rotated vs unrotated, cell by cell (same i,j ordering) ---
print("=== rotated (27.5 deg) vs unrotated 2D, cell-by-cell max |diff| ===")
for name, col in [("x_axial", 0), ("rho", 1), ("u_axial", 3), ("P", 5), ("v_trans", 7)]:
    d = np.max(np.abs(p2d[:, col] - prt[:, col]))
    print(f"  {name:8s}: {d:.3e}")

# --- 2D spanwise uniformity: all cells in a column should be identical ---
nx, ny = 200, 50
rho2d = p2d[:, 1].reshape(ny, nx)
print(f"\n2D spanwise nonuniformity (max over columns of rho spread): "
      f"{np.max(rho2d.max(axis=0) - rho2d.min(axis=0)):.3e}")

# --- plots ---
fig, axes = plt.subplots(1, 3, figsize=(15, 4.2), sharex=True)
cases = [("1D (400x1)", p1d), ("2D (200x50)", p2d), ("2D rotated 27.5deg", prt)]
for ax, (title, p) in zip(axes, cases):
    o = np.argsort(p[:, 0])
    ax.plot(p[o, 0], p[o, 2], "k-", lw=1, label="exact")
    ax.plot(p[o, 0], p[o, 1], "C0.", ms=2, label="numerical")
    ax.set_title(f"Sod density, {title}")
    ax.set_xlabel("x (tube axis)")
    ax.legend()
axes[0].set_ylabel("rho")
fig.tight_layout()
fig.savefig("sod_density.png", dpi=130)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
o = np.argsort(p2d[:, 0])
for ax, col, colex, name in [(axes[0], 3, 4, "u"), (axes[1], 5, 6, "P")]:
    ax.plot(p2d[o, 0], p2d[o, colex], "k-", lw=1, label="exact")
    ax.plot(p2d[o, 0], p2d[o, col], "C0.", ms=2, label="2D num")
    ax.plot(prt[o, 0], prt[o, col], "C3.", ms=1, label="rotated num")
    ax.set_title(f"Sod {name}, 2D vs rotated")
    ax.set_xlabel("x (tube axis)")
    ax.legend()
fig.tight_layout()
fig.savefig("sod_u_P.png", dpi=130)
print("\nplots: sod_density.png, sod_u_P.png")

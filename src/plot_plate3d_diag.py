"""Session 4 investigation: diagnostic visualization of the explicit
RK3 100k-iteration 3D flat-plate run (plate_test/), looking for visible
near-wall artifacts now that every formula-level check has come back
clean. Nx=100, Ny=100, dy1=1e-5 (extreme wall-normal stretching)."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Nx, Ny = 100, 100
gam, Rgas, Minf = 1.4, 287.0, 5.0
rho_inf, P_inf = 0.005, 430.5
T_inf = P_inf / (rho_inf * Rgas)
a_inf = np.sqrt(gam * P_inf / rho_inf)
u_inf = Minf * a_inf

d = np.loadtxt("plate_test/U_final3d.dat", skiprows=2)
x, y, z, rho, u, v, w, p = d.T
npts = Nx * Ny
X = x[:npts].reshape(Ny, Nx)
Y = y[:npts].reshape(Ny, Nx)
R = rho[:npts].reshape(Ny, Nx)
U = u[:npts].reshape(Ny, Nx)
V = v[:npts].reshape(Ny, Nx)
Wc = w[:npts].reshape(Ny, Nx)
P = p[:npts].reshape(Ny, Nx)
T = P / (R * Rgas)

fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# (a) full-domain u/u_inf contour
cf0 = axes[0,0].contourf(X, Y*1000, U/u_inf, levels=60, cmap="jet")
axes[0,0].set_title("u/u_inf, full domain")
axes[0,0].set_xlabel("x [m]"); axes[0,0].set_ylabel("y [mm]")
fig.colorbar(cf0, ax=axes[0,0])

# (b) near-wall zoom (first 2mm)
mask_near = Y[:,0] < 0.002
cf1 = axes[0,1].contourf(X[mask_near,:], Y[mask_near,:]*1000, U[mask_near,:]/u_inf, levels=60, cmap="jet")
axes[0,1].set_title("u/u_inf, near-wall zoom (y<2mm)")
axes[0,1].set_xlabel("x [m]"); axes[0,1].set_ylabel("y [mm]")
fig.colorbar(cf1, ax=axes[0,1])

# (c) velocity profiles at several x, near-wall zoom, LINEAR y so any
# non-monotonicity/oscillation is visible directly
for xs, col in zip([0.1, 0.2, 0.3, 0.4], ["C0","C1","C2","C3"]):
    i = np.argmin(np.abs(X[0,:]-xs))
    axes[1,0].plot(U[:,i]/u_inf, Y[:,i]*1000, "-o", ms=2, color=col, label=f"x={X[0,i]:.2f}")
axes[1,0].set_xlabel("u/u_inf"); axes[1,0].set_ylabel("y [mm]")
axes[1,0].set_ylim(0, 3)
axes[1,0].set_title("velocity profiles, near-wall zoom")
axes[1,0].legend(fontsize=8); axes[1,0].grid(alpha=0.3)

# (d) SAME profiles but zoomed to the first 20 wall-normal cells only,
# to look for wiggles/overshoots right at the wall
for xs, col in zip([0.1, 0.2, 0.3, 0.4], ["C0","C1","C2","C3"]):
    i = np.argmin(np.abs(X[0,:]-xs))
    axes[1,1].plot(U[:20,i]/u_inf, Y[:20,i]*1000, "-o", ms=4, color=col, label=f"x={X[0,i]:.2f}")
axes[1,1].set_xlabel("u/u_inf"); axes[1,1].set_ylabel("y [mm]")
axes[1,1].set_title("first 20 wall-normal cells only")
axes[1,1].legend(fontsize=8); axes[1,1].grid(alpha=0.3)

plt.tight_layout()
plt.savefig("plate3d_diag.png", dpi=140)
print("wrote plate3d_diag.png")

# --- v (wall-normal velocity) and w (spanwise) sanity ---
print()
print("v range:", V.min(), V.max(), " (should be small/smoothly varying, blowing/suction ok)")
print("w range:", Wc.min(), Wc.max(), " (should be ~0, no z-variation in this problem)")
print()
i = np.argmin(np.abs(X[0,:]-0.3))
print(f"first 10 wall-normal cells at x={X[0,i]:.3f}:")
print(f"{'y[mm]':>10} {'u/u_inf':>10} {'v':>10} {'T[K]':>10}")
for j in range(10):
    print(f"{Y[j,i]*1000:10.5f} {U[j,i]/u_inf:10.5f} {V[j,i]:10.4f} {T[j,i]:10.2f}")

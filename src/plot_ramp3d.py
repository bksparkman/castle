"""Phase 3 Session 4: 3D ramp (M=2.5, 15 deg, implicit DPLR line relaxation)
symmetry-plane visualization. The case has no physical z-variation (uniform
freestream over a 2D-extruded ramp), so this also serves as a sanity check:
all Nz k-layers should show an (almost) identical Mach/pressure field --
comparing two different k-slices is a cheap cross-check that the k-face
flux/BC pipeline isn't leaking any spurious 3D structure into a physically
2D problem.

Reads the plain-text write_soln3d dump (run_ramp_imp3d/U_final3d.dat),
columns: x y z rho u v w p, in i-fastest/j/k order (Nx=41, Ny=21, Nz=3).
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Nx, Ny, Nz = 41, 21, 3
gamma = 1.4

d = np.loadtxt("run_ramp_imp3d/U_final3d.dat", skiprows=2)
x, y, z, rho, u, v, w, p = d.T

def layer(k):
    lo, hi = k*Nx*Ny, (k+1)*Nx*Ny
    X = x[lo:hi].reshape(Ny, Nx)
    Y = y[lo:hi].reshape(Ny, Nx)
    R = rho[lo:hi].reshape(Ny, Nx)
    U = u[lo:hi].reshape(Ny, Nx)
    V = v[lo:hi].reshape(Ny, Nx)
    P = p[lo:hi].reshape(Ny, Nx)
    return X, Y, R, U, V, P

X0, Y0, R0, U0, V0, P0 = layer(0)          # k=1: z=0 symmetry plane
X1, Y1, R1, U1, V1, P1 = layer(Nz // 2)    # mid k-layer

c0 = np.sqrt(gamma * P0 / R0)
Mach0 = np.sqrt(U0**2 + V0**2) / c0

fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
cf0 = axes[0].contourf(X0, Y0, Mach0, levels=50, cmap="jet")
axes[0].set_title("3D ramp (k=1 symmetry plane), Mach number -- M=2.5, 15 deg")
axes[0].set_ylabel("y [m]")
axes[0].set_aspect("equal")
fig.colorbar(cf0, ax=axes[0], label="Mach")

cf1 = axes[1].contourf(X0, Y0, P0 / 1e5, levels=50, cmap="jet")
axes[1].set_title("Static pressure [bar]")
axes[1].set_xlabel("x [m]")
axes[1].set_ylabel("y [m]")
axes[1].set_aspect("equal")
fig.colorbar(cf1, ax=axes[1], label="P [bar]")

plt.tight_layout()
plt.savefig("ramp3d_mach_pressure.png", dpi=150)
print("Saved ramp3d_mach_pressure.png")
print("Mach range:", Mach0.min(), Mach0.max())
print("P range:", P0.min(), P0.max())

# --- k-layer uniformity check (no physical z-variation expected) ---
print("\nk=1 vs mid-k layer max|diff| (should be ~0, no z-variation in this case):")
print(f"  rho: {np.max(np.abs(R0 - R1)):.3e}")
print(f"  u:   {np.max(np.abs(U0 - U1)):.3e}")
print(f"  P:   {np.max(np.abs(P0 - P1)):.3e}")

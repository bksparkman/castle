"""Phase 3 Session 4: 3D viscous flat-plate validation, 2D vs 3D at
MATCHED resolution (Nx=80, Ny=50, dy1=1e-4 -- deliberately coarser than
the fully-resolved 2D plate.nml validation case, dy1=2e-5, so this is a
"does 3D reproduce 2D" consistency check at a tractable resolution, not
a tight quantitative Blasius match).

Same Cf(x) method as analyze_plate.py: tau_w = mu(T_w) * du/dy|_wall
from a two-cell one-sided parabolic fit (u(0)=0 exactly), T_w from a
zero-slope (adiabatic) parabolic fit.

Inputs:
  run_plate2d_matched/U_final.dat   (2D, Tecplot POINT, X Y rho u v P)
  U_final3d.dat                     (3D, write_soln3d plain text,
                                     x y z rho u v w p, i-fastest/j/k;
                                     k=1 slice extracted -- same
                                     symmetry plane as plot_ramp3d.py)
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Nx, Ny = 80, 50
gam, Rgas, Minf = 1.4, 287.0, 5.0
rho_inf, P_inf, Pr = 0.005, 430.5, 0.71

T_inf = P_inf / (rho_inf * Rgas)
a_inf = np.sqrt(gam * P_inf / rho_inf)
u_inf = Minf * a_inf

def sutherland(T):
    return 1.458e-6 * T * np.sqrt(T) / (T + 110.4)

mu_inf = sutherland(T_inf)
Re1 = rho_inf * u_inf / mu_inf
Re_x_arr = None

def wall_cf(x, y1, y2, u1, u2, T1, T2):
    dudy_w = (u1 * y2**2 - u2 * y1**2) / (y1 * y2 * (y2 - y1))
    T_w = (T1 * y2**2 - T2 * y1**2) / (y2**2 - y1**2)
    tau_w = sutherland(T_w) * dudy_w
    return tau_w / (0.5 * rho_inf * u_inf**2), T_w

# --- 2D (matched resolution, implicit DPLR) ---
d2 = np.loadtxt("run_plate2d_matched/U_final.dat", skiprows=3)
X2 = d2[:, 0].reshape(Ny, Nx); Y2 = d2[:, 1].reshape(Ny, Nx)
rho2 = d2[:, 2].reshape(Ny, Nx); u2 = d2[:, 3].reshape(Ny, Nx); P2 = d2[:, 5].reshape(Ny, Nx)
T2 = P2 / (rho2 * Rgas)
x2 = X2[0, :]
Cf2, Tw2 = wall_cf(x2, Y2[0, :], Y2[1, :], u2[0, :], u2[1, :], T2[0, :], T2[1, :])

# --- 3D (matched resolution, k=1 symmetry-plane slice) ---
d3 = np.loadtxt("U_final3d.dat", skiprows=2)
x3all, y3all, z3all, rho3all, u3all, v3all, w3all, p3all = d3.T
npts = Nx * Ny
X3 = x3all[:npts].reshape(Ny, Nx); Y3 = y3all[:npts].reshape(Ny, Nx)
rho3 = rho3all[:npts].reshape(Ny, Nx); u3 = u3all[:npts].reshape(Ny, Nx)
P3 = p3all[:npts].reshape(Ny, Nx)
T3 = P3 / (rho3 * Rgas)
x3 = X3[0, :]
Cf3, Tw3 = wall_cf(x3, Y3[0, :], Y3[1, :], u3[0, :], u3[1, :], T3[0, :], T3[1, :])

Re_x = Re1 * x2

Cf_blasius = 0.664 / np.sqrt(Re_x)
r_rec = np.sqrt(Pr)
Taw = T_inf * (1.0 + r_rec * 0.5 * (gam - 1.0) * Minf**2)
Tstar = T_inf * (0.5 + 0.5 * Taw / T_inf + 0.22 * r_rec * 0.5 * (gam - 1.0) * Minf**2)
Cstar = (T_inf / Tstar) * sutherland(Tstar) / mu_inf
Cf_eckert = 0.664 * np.sqrt(Cstar) / np.sqrt(Re_x)

print(f"freestream: T={T_inf:.1f} K  u={u_inf:.1f} m/s  mu={mu_inf:.3e}  Re/m={Re1:.3e}")
print(f"adiabatic:  Taw={Taw:.0f} K   T*={Tstar:.0f} K   sqrt(C*)={np.sqrt(Cstar):.3f}")
print()

mask = (x2 > 0.2) & (x2 < 0.45)
print("2D (matched, coarse dy1=1e-4):")
print(f"  mean Cf/Cf_Blasius over x in (0.2,0.45): {np.mean(Cf2[mask]/Cf_blasius[mask]):.3f}")
print(f"  mean Cf/Cf_Eckert  over x in (0.2,0.45): {np.mean(Cf2[mask]/Cf_eckert[mask]):.3f}")
print("3D (matched resolution, k=1 slice):")
print(f"  mean Cf/Cf_Blasius over x in (0.2,0.45): {np.mean(Cf3[mask]/Cf_blasius[mask]):.3f}")
print(f"  mean Cf/Cf_Eckert  over x in (0.2,0.45): {np.mean(Cf3[mask]/Cf_eckert[mask]):.3f}")
print()
print("3D vs 2D direct comparison (both at Nx=80,Ny=50,dy1=1e-4):")
print(f"  Cf:  L1={np.mean(np.abs(Cf3-Cf2)):.4e}  Linf={np.max(np.abs(Cf3-Cf2)):.4e}")
print(f"  mean Cf3/Cf2 over x in (0.2,0.45): {np.mean(Cf3[mask]/Cf2[mask]):.4f}")

# --- plots ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))

ax1.loglog(Re_x, Cf2, "C0-", lw=1.6, label="2D (matched res.)")
ax1.loglog(Re_x, Cf3, "C1--", lw=1.6, label="3D (k=1 slice)")
ax1.loglog(Re_x, Cf_blasius, "k:", lw=1.0, label=r"Blasius $0.664/\sqrt{Re_x}$")
ax1.loglog(Re_x, Cf_eckert, "k-.", lw=1.0, label=rf"Eckert ref-T $\sqrt{{C^*}}$={np.sqrt(Cstar):.2f}")
ax1.set_xlabel(r"$Re_x$"); ax1.set_ylabel(r"$C_f$")
ax1.set_title("M5 flat plate, skin friction: 2D vs 3D")
ax1.legend(fontsize=8); ax1.grid(True, which="both", alpha=0.3)

i2 = np.argmin(np.abs(x2 - 0.35)); i3 = np.argmin(np.abs(x3 - 0.35))
ax2.plot(u2[:, i2] / u_inf, Y2[:, i2] * 1000, "C0.-", ms=3, lw=0.8, label="2D")
ax2.plot(u3[:, i3] / u_inf, Y3[:, i3] * 1000, "C1x--", ms=4, lw=0.8, label="3D (k=1)")
ax2.set_xlabel(r"$u/u_\infty$"); ax2.set_ylabel("y [mm]")
ax2.set_ylim(0, 30)
ax2.set_title(f"velocity profile at x = {x2[i2]:.2f} m")
ax2.legend(fontsize=8); ax2.grid(alpha=0.3)

plt.tight_layout()
plt.savefig("plate3d_cf.png", dpi=130)
print("\nwrote plate3d_cf.png")

"""Stage 7 validation: M5 flat-plate skin friction vs. laminar correlations.

Reads U_final.dat (Tecplot POINT, variables X Y rho u v P, I=Nx j-outer),
computes Cf(x) from the wall cells (no-slip wall at y=0, adiabatic):

    tau_w = mu(T_w) * du/dy|_wall

with a two-cell one-sided derivative that enforces u(0) = 0 exactly and
T_w from a zero-slope (adiabatic) parabolic fit. Compares against:

  incompressible Blasius:     Cf = 0.664 / sqrt(Re_x)
  Eckert reference T (M5):    Cf = 0.664 sqrt(C*) / sqrt(Re_x),
      T*/Te = 0.5 + 0.5 Tw/Te + 0.22 r (gam-1)/2 M^2,  r = sqrt(Pr),
      Tw = Taw = Te (1 + r (gam-1)/2 M^2),
      C* = (rho* mu*)/(rho_e mu_e) = (Te/T*) mu(T*)/mu(Te)   (Chapman-Rubesin)
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- case parameters (must match inputs/plate.nml) ---
Nx, Ny  = 100, 80
gam     = 1.4
Rgas    = 287.0
Minf    = 5.0
rho_inf = 0.005
P_inf   = 430.5
Pr      = 0.71

T_inf = P_inf / (rho_inf * Rgas)
a_inf = np.sqrt(gam * P_inf / rho_inf)
u_inf = Minf * a_inf

def sutherland(T):
    return 1.458e-6 * T * np.sqrt(T) / (T + 110.4)

mu_inf = sutherland(T_inf)
Re1 = rho_inf * u_inf / mu_inf          # unit Reynolds number

# --- read solution ---
data = np.loadtxt("U_final.dat", skiprows=3)
X   = data[:, 0].reshape(Ny, Nx)
Y   = data[:, 1].reshape(Ny, Nx)
rho = data[:, 2].reshape(Ny, Nx)
u   = data[:, 3].reshape(Ny, Nx)
P   = data[:, 5].reshape(Ny, Nx)
T   = P / (rho * Rgas)

x  = X[0, :]
y1 = Y[0, :]                 # first cell-center height
y2 = Y[1, :]
u1, u2 = u[0, :], u[1, :]
T1, T2 = T[0, :], T[1, :]

# du/dy at wall: parabola through (0,0), (y1,u1), (y2,u2)
dudy_w = (u1 * y2**2 - u2 * y1**2) / (y1 * y2 * (y2 - y1))
# adiabatic wall T: parabola with zero slope at the wall
T_w = (T1 * y2**2 - T2 * y1**2) / (y2**2 - y1**2)

tau_w = sutherland(T_w) * dudy_w
Cf = tau_w / (0.5 * rho_inf * u_inf**2)

Re_x = Re1 * x
Cf_blasius = 0.664 / np.sqrt(Re_x)

# Eckert reference-temperature correlation (adiabatic wall)
r_rec = np.sqrt(Pr)
Taw   = T_inf * (1.0 + r_rec * 0.5 * (gam - 1.0) * Minf**2)
Tstar = T_inf * (0.5 + 0.5 * Taw / T_inf + 0.22 * r_rec * 0.5 * (gam - 1.0) * Minf**2)
Cstar = (T_inf / Tstar) * sutherland(Tstar) / mu_inf
Cf_eckert = 0.664 * np.sqrt(Cstar) / np.sqrt(Re_x)

print(f"freestream: T={T_inf:.1f} K  u={u_inf:.1f} m/s  mu={mu_inf:.3e}  Re/m={Re1:.3e}")
print(f"adiabatic:  Taw={Taw:.0f} K   T*={Tstar:.0f} K   C*={Cstar:.3f}  sqrt(C*)={np.sqrt(Cstar):.3f}")
print(f"computed wall T (mid-plate avg): {np.mean(T_w[Nx//4:3*Nx//4]):.0f} K")
print()
print(f"{'x [m]':>7} {'Re_x':>10} {'Cf comp':>10} {'Cf Blasius':>11} {'Cf Eckert':>10} "
      f"{'comp/Blas':>10} {'comp/Eck':>9}")
for xs in [0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45]:
    i = np.argmin(np.abs(x - xs))
    print(f"{x[i]:7.3f} {Re_x[i]:10.3e} {Cf[i]:10.5f} {Cf_blasius[i]:11.5f} "
          f"{Cf_eckert[i]:10.5f} {Cf[i]/Cf_blasius[i]:10.3f} {Cf[i]/Cf_eckert[i]:9.3f}")

# average ratio over the downstream half (away from leading-edge
# viscous interaction and the outflow boundary)
mask = (x > 0.2) & (x < 0.45)
print()
print(f"mean Cf/Cf_Blasius  over x in (0.2, 0.45): {np.mean(Cf[mask]/Cf_blasius[mask]):.3f}")
print(f"mean Cf/Cf_Eckert   over x in (0.2, 0.45): {np.mean(Cf[mask]/Cf_eckert[mask]):.3f}")

# --- plots: Cf(x) and a wall-normal velocity profile ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))

ax1.loglog(Re_x, Cf, "k-", lw=1.8, label="computed")
ax1.loglog(Re_x, Cf_blasius, "b--", lw=1.2, label=r"Blasius $0.664/\sqrt{Re_x}$")
ax1.loglog(Re_x, Cf_eckert, "r-.", lw=1.2,
           label=rf"Eckert ref-T  $0.664\sqrt{{C^*}}/\sqrt{{Re_x}}$, $\sqrt{{C^*}}$={np.sqrt(Cstar):.2f}")
ax1.set_xlabel(r"$Re_x$")
ax1.set_ylabel(r"$C_f$")
ax1.set_title("M5 adiabatic flat plate, skin friction")
ax1.legend(fontsize=8)
ax1.grid(True, which="both", alpha=0.3)

# velocity profile at x = 0.35 in similarity coordinates
i = np.argmin(np.abs(x - 0.35))
eta = Y[:, i] * np.sqrt(u_inf / (2.0 * (mu_inf / rho_inf) * x[i]))  # Blasius eta (incomp.)
ax2.plot(u[:, i] / u_inf, Y[:, i] * 1000, "k.-", ms=3, lw=0.8)
ax2.set_xlabel(r"$u/u_\infty$")
ax2.set_ylabel("y [mm]")
ax2.set_ylim(0, 30)
ax2.set_title(f"velocity profile at x = {x[i]:.2f} m")
ax2.grid(alpha=0.3)

plt.tight_layout()
plt.savefig("plate_cf.png", dpi=130)
print("\nwrote plate_cf.png")

"""Stage 3: ramp oblique-shock and cylinder bow-shock checks against theory."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

g = 1.4
P0 = 1.0e5
r0 = 0.1

def load(fname, nx, ny):
    d = np.loadtxt(fname, skiprows=3)
    return [d[:, k].reshape(ny, nx) for k in range(6)]  # x y rho u v P

# ================= RAMP =================
nx, ny = 101, 51
X, Y, R, U, V, P = load("U_final_ramp.dat", nx, ny)
M = 2.5

# theta-beta-M: solve for weak-shock beta at theta=15deg
th = np.radians(15.0)
def tbm(beta):
    return np.tan(th) - 2.0/np.tan(beta)*(M**2*np.sin(beta)**2 - 1)/(M**2*(g+np.cos(2*beta))+2)
from scipy.optimize import brentq
beta = brentq(tbm, np.radians(20), np.radians(60))
M1n = M*np.sin(beta)
p_ratio = 1 + 2*g/(g+1)*(M1n**2 - 1)
print(f"=== RAMP M2.5, 15 deg ===")
print(f"theory: beta = {np.degrees(beta):.2f} deg, p2/p1 = {p_ratio:.3f}")

# measured shock front: mid-pressure crossing along each cell row
Pmid = 0.5*(P0 + p_ratio*P0)
xs, ys = [], []
for j in range(ny):
    row_p, row_x, row_y = P[j], X[j], Y[j]
    idx = np.where((row_p[:-1] < Pmid) & (row_p[1:] >= Pmid))[0]
    if len(idx) == 0:
        continue
    i = idx[0]
    f = (Pmid - row_p[i])/(row_p[i+1] - row_p[i])
    xs.append(row_x[i] + f*(row_x[i+1]-row_x[i]))
    ys.append(row_y[i] + f*(row_y[i+1]-row_y[i]))
xs, ys = np.array(xs), np.array(ys)
sel = (ys > 0.03) & (ys < 0.20)     # clear of wall smearing and top-wall reflection
coef = np.polyfit(xs[sel], ys[sel], 1)
beta_meas = np.degrees(np.arctan(coef[0]))
print(f"measured shock angle (fit over y in [0.03,0.20]): {beta_meas:.2f} deg "
      f"(err {beta_meas-np.degrees(beta):+.2f} deg)")
x_origin = xs[sel][0] - ys[sel][0]/coef[0]
print(f"shock foot extrapolated to y=0 at x = {np.interp(0.0, ys[sel], xs[sel]):.3f} "
      f"(ramp corner at x = {1/3:.3f})")

# post-shock pressure on the ramp surface, mid-ramp
mask = (X[0] > 0.50) & (X[0] < 0.62)
p2_meas = P[0][mask].mean()
print(f"measured p2/p1 on ramp surface (x in [0.50,0.62]): {p2_meas/P0:.3f} "
      f"(theory {p_ratio:.3f}, err {100*(p2_meas/P0/p_ratio-1):+.1f}%)")

fig, ax = plt.subplots(figsize=(9, 3.4))
cs = ax.contourf(X, Y, P/P0, levels=30, cmap="viridis")
yy = np.linspace(0.0, 0.25, 10)
ax.plot(1/3 + yy/np.tan(beta), yy, "r--", lw=1.2, label=f"theory beta={np.degrees(beta):.1f} deg")
fig.colorbar(cs, label="P/P0")
ax.set_title("Ramp M2.5: pressure, first-order MSW1")
ax.legend(); ax.set_aspect("equal")
fig.tight_layout(); fig.savefig("ramp_pressure.png", dpi=130)

# ================= CYLINDER =================
X, Y, R, U, V, P = load("U_final_cyl.dat", nx, ny)
M = 5.0
c_inf = np.sqrt(g*P0/r0)

# stagnation line = middle angular index (theta ~ 0), runs from outer boundary to wall
imid = nx//2
xline, pline = X[:, imid], P[:, imid]     # j = 0 (wall) .. ny-1 (outer)
# order from far field toward wall (x decreasing? x from -0.25 (outer) to -0.1 (wall))
order = np.argsort(xline)
xline, pline = xline[order], pline[order]  # increasing x: outer -> wall

# normal-shock post pressure & pitot pressure
p2_ns = P0*(1 + 2*g/(g+1)*(M**2-1))
pitot = P0*((g+1)**2*M**2/(4*g*M**2 - 2*(g-1)))**(g/(g-1)) * ((1-g+2*g*M**2)/(g+1))
Pmid = 0.5*(P0 + p2_ns)
idx = np.where((pline[:-1] < Pmid) & (pline[1:] >= Pmid))[0][0]
f = (Pmid - pline[idx])/(pline[idx+1]-pline[idx])
x_shock = xline[idx] + f*(xline[idx+1]-xline[idx])
standoff = abs(x_shock) - 0.1
billig = 0.386*np.exp(4.67/M**2)*0.1
print(f"\n=== CYLINDER M5 ===")
print(f"shock standoff on stagnation line: {standoff:.4f} m "
      f"(Billig correlation {billig:.4f} m, err {100*(standoff/billig-1):+.1f}%)")
p_stag = P[0, imid]
print(f"stagnation-point wall pressure: {p_stag:.4e} Pa "
      f"(Rayleigh pitot {pitot:.4e} Pa, err {100*(p_stag/pitot-1):+.1f}%)")
# symmetry check: pressure field mirrored about stagnation line
asym = np.max(np.abs(P - P[:, ::-1]))/pitot
print(f"bow-shock symmetry: max |P(i)-P(mirror)|/pitot = {asym:.2e}")

fig, ax = plt.subplots(figsize=(6, 6))
cs = ax.contourf(X, Y, P/P0, levels=30, cmap="viridis")
thw = np.linspace(0, 2*np.pi, 200)
ax.fill(0.1*np.cos(thw), 0.1*np.sin(thw), color="0.3")
ax.plot([x_shock], [Y[:, imid][order][idx]], "r+", ms=12)
fig.colorbar(cs, label="P/P0")
ax.set_title("Cylinder M5: pressure, first-order MSW1")
ax.set_aspect("equal")
fig.tight_layout(); fig.savefig("cyl_pressure.png", dpi=130)
print("\nplots: ramp_pressure.png, cyl_pressure.png")

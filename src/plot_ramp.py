import numpy as np
import matplotlib.pyplot as plt

def read_tec_point(fname):
    with open(fname) as f:
        lines = f.readlines()
    # find ZONE line
    zline = [l for l in lines if l.strip().startswith('ZONE')][0]
    import re
    I = int(re.search(r'I=\s*(\d+)', zline).group(1))
    J = int(re.search(r'J=\s*(\d+)', zline).group(1))
    data_start = lines.index(zline) + 1
    data = np.loadtxt(lines[data_start:data_start+I*J])
    X = data[:,0].reshape(J,I)
    Y = data[:,1].reshape(J,I)
    rho = data[:,2].reshape(J,I)
    u = data[:,3].reshape(J,I)
    v = data[:,4].reshape(J,I)
    P = data[:,5].reshape(J,I)
    return X, Y, rho, u, v, P

X, Y, rho, u, v, P = read_tec_point('U_final.dat')
gamma = 1.4
c = np.sqrt(gamma*P/rho)
Mach = np.sqrt(u**2+v**2)/c

fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

cf0 = axes[0].contourf(X, Y, Mach, levels=50, cmap='jet')
axes[0].set_title('Mach number — M=2.5, 15° ramp')
axes[0].set_ylabel('y [m]')
axes[0].set_aspect('equal')
fig.colorbar(cf0, ax=axes[0], label='Mach')

cf1 = axes[1].contourf(X, Y, P/1e5, levels=50, cmap='jet')
axes[1].set_title('Static pressure [bar]')
axes[1].set_xlabel('x [m]')
axes[1].set_ylabel('y [m]')
axes[1].set_aspect('equal')
fig.colorbar(cf1, ax=axes[1], label='P [bar]')

plt.tight_layout()
plt.savefig('ramp_mach_pressure.png', dpi=150)
print("Saved ramp_mach_pressure.png")
print("Mach range:", Mach.min(), Mach.max())
print("P range:", P.min(), P.max())

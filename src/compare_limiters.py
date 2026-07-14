"""Compare MUSCL limiters on the M2.5, 15-degree compression-ramp case.

Reads one solver output (U_final.plt or .dat) per limiter, measures the
captured oblique-shock thickness on wall-parallel cell rows, and checks the
post-shock plateau against exact oblique-shock theory. Less dissipative
limiters capture the shock in fewer cells.

Usage:
  python compare_limiters.py --out cmp.png label=path [label=path ...]

Example:
  python compare_limiters.py --out ramp_limiters.png \
      first-order=run_ramp/U_final.plt minmod=run_lim1/U_final.plt \
      vanAlbada=run_lim4/U_final.plt vanLeer=run_lim2/U_final.plt \
      superbee=run_lim3/U_final.plt
"""

import argparse
import sys

import numpy as np

from plot_flow import read_tecplot, SURFACE, INK, INK_2, MUTED, BASELINE

GAMMA = 1.4
MACH = 2.5
THETA_DEG = 15.0
X_CORNER = 1.0 / 3.0  # ramp starts at Lx/3 (ramp_grid in makegrid.f90)

# Fixed categorical slot order (reference dataviz palette, light mode).
# Colors follow the entity: a run keeps its color no matter which runs
# are plotted together.
SERIES_COLORS = {
    "first-order": "#2a78d6",  # blue
    "minmod":      "#1baf7a",  # aqua
    "vanAlbada":   "#eda100",  # yellow
    "vanLeer":     "#008300",  # green
    "superbee":    "#4a3aa7",  # violet
    "unlimited":   "#e34948",  # red
}


def oblique_shock(M1, theta_deg, gamma=GAMMA):
    """Weak-branch oblique shock: returns (beta_deg, P2/P1, M2)."""
    theta = np.radians(theta_deg)

    def theta_of_beta(beta):
        m2 = (M1 * np.sin(beta)) ** 2
        return np.arctan(2.0 / np.tan(beta) * (m2 - 1.0) /
                         (M1**2 * (gamma + np.cos(2 * beta)) + 2.0))

    lo = np.arcsin(1.0 / M1) + 1e-9   # Mach angle
    # Weak solution: bisect between the Mach angle and the beta of max theta
    betas = np.linspace(lo, np.pi / 2, 20001)
    thetas = theta_of_beta(betas)
    bmax = betas[np.argmax(thetas)]
    hi = bmax
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if theta_of_beta(mid) < theta:
            lo = mid
        else:
            hi = mid
    beta = 0.5 * (lo + hi)
    m1n2 = (M1 * np.sin(beta)) ** 2
    p_ratio = 1.0 + 2.0 * gamma / (gamma + 1.0) * (m1n2 - 1.0)
    m2n2 = (1.0 + 0.5 * (gamma - 1.0) * m1n2) / (gamma * m1n2 - 0.5 * (gamma - 1.0))
    M2 = np.sqrt(m2n2) / np.sin(beta - theta)
    return np.degrees(beta), p_ratio, M2


def shock_metrics(zone, jrows, p_ratio_exact, beta_deg):
    """Shock width (in x and in cells) and post-shock plateau, averaged
    over the given wall-parallel rows. Rows must cross the shock with a
    clean plateau on both sides (low rows, upstream of the expansion)."""
    tanb = np.tan(np.radians(beta_deg))
    widths_x, widths_cells, plateaus = [], [], []
    for j in jrows:
        x = zone.data["X"][j, :]
        p = zone.data["P"][j, :]
        p1 = p[x < 0.9 * X_CORNER].mean()
        # theoretical shock station at this row's height
        y = zone.data["Y"][j, np.searchsorted(x, X_CORNER)]
        xs = X_CORNER + y / tanb
        post = (x > xs + 0.07) & (x < 0.63)
        p2 = p[post].mean()
        lo, hi = p1 + 0.10 * (p2 - p1), p1 + 0.90 * (p2 - p1)
        # first up-crossings of the 10% / 90% levels
        above_lo = np.nonzero(p > lo)[0]
        above_hi = np.nonzero(p > hi)[0]
        if len(above_lo) == 0 or len(above_hi) == 0:
            continue
        i10, i90 = above_lo[0], above_hi[0]

        def cross(i, level):
            if i == 0:
                return x[0]
            f = (level - p[i - 1]) / (p[i] - p[i - 1])
            return x[i - 1] + f * (x[i] - x[i - 1])

        x10, x90 = cross(i10, lo), cross(i90, hi)
        dx = np.diff(x).mean()
        widths_x.append(x90 - x10)
        widths_cells.append((x90 - x10) / dx)
        plateaus.append(p2 / p1)
    return (np.mean(widths_x), np.mean(widths_cells), np.mean(plateaus))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", help="label=path pairs")
    ap.add_argument("--out", default="ramp_limiter_comparison.png")
    ap.add_argument("--jrow", type=int, default=10,
                    help="row (0-based j) for the profile overlay")
    ap.add_argument("--jband", default="6:16",
                    help="row band lo:hi for the averaged metrics")
    args = ap.parse_args()

    beta, p_ratio, M2 = oblique_shock(MACH, THETA_DEG)
    print(f"Oblique-shock theory: M1={MACH}, theta={THETA_DEG} deg "
          f"-> beta={beta:.3f} deg, P2/P1={p_ratio:.4f}, M2={M2:.4f}\n")

    jlo, jhi = (int(v) for v in args.jband.split(":"))
    jband = range(jlo, jhi)

    results = []
    for spec in args.runs:
        label, path = spec.split("=", 1)
        zone = read_tecplot(path)[-1]
        wx, wc, pp = shock_metrics(zone, jband, p_ratio, beta)
        results.append((label, zone, wx, wc, pp))

    print(f"Shock metrics, rows j={jlo}..{jhi - 1} (10%-90% pressure rise):")
    print(f"{'limiter':>14} {'width [x]':>12} {'width [cells]':>14} "
          f"{'P2/P1':>9} {'err vs exact':>13}")
    for label, _, wx, wc, pp in results:
        print(f"{label:>14} {wx:12.5f} {wc:14.2f} {pp:9.4f} "
              f"{100 * (pp / p_ratio - 1):+12.3f}%")

    # ------------------------------------------------------------------
    # Overlay plot: full row profile + zoom on the shock
    # ------------------------------------------------------------------
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 8), dpi=150)
    fig.patch.set_facecolor(SURFACE)

    j = args.jrow
    for label, zone, _, _, _ in results:
        x = zone.data["X"][j, :]
        p = zone.data["P"][j, :]
        p1 = p[x < 0.9 * X_CORNER].mean()
        color = SERIES_COLORS.get(label, MUTED)
        for ax in (ax1, ax2):
            ax.plot(x, p / p1, color=color, lw=2, label=label)

    y_row = results[0][1].data["Y"][j, 0]
    xs = X_CORNER + y_row / np.tan(np.radians(beta))
    for ax in (ax1, ax2):
        ax.axhline(p_ratio, color=BASELINE, lw=1, ls="--", zorder=0)
        ax.set_facecolor(SURFACE)
        ax.tick_params(colors=MUTED)
        ax.set_ylabel("P / P1", color=INK_2)
        for s in ax.spines.values():
            s.set_color(BASELINE)
        ax.grid(color="#e1e0d9", lw=0.5)
    ax1.text(0.02, p_ratio + 0.06, "oblique-shock theory", color=INK_2,
             ha="left", fontsize=8)
    ax1.set_title(f"M{MACH} / {THETA_DEG:.0f}\N{DEGREE SIGN} ramp — wall-parallel row j={j} "
                  f"(y\N{ALMOST EQUAL TO}{y_row:.3f})", color=INK)
    ax1.legend(loc="upper left", framealpha=0)
    ax2.set_xlim(xs - 0.06, xs + 0.10)
    ax2.set_title("zoom: captured shock", color=INK)
    ax2.set_xlabel("x", color=INK_2)
    fig.tight_layout()
    fig.savefig(args.out, facecolor=SURFACE)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()

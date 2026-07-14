"""Read and visualize CASTLE flowfield output.

Handles both output formats the solver writes:
  - ASCII Tecplot .dat  (TITLE/VARIABLES/ZONE ... F=POINT), multi-zone
  - Binary Tecplot .plt (legacy TDV112), multi-zone, block-packed doubles

Usage:
  python plot_flow.py U_final.plt                    # pressure contours, last zone
  python plot_flow.py U_final.dat --var Mach         # derived variable
  python plot_flow.py solution_animation.plt --list  # enumerate zones
  python plot_flow.py U_final.plt --var Density --zone 0 --out rho.png

Both readers return the same structure, so anything downstream
(compare_limiters.py, notebooks) is format-agnostic.
"""

import argparse
import re
import struct
import sys

import numpy as np

GAMMA = 1.4

# Reference dataviz palette (light mode)
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
BASELINE = "#c3c2b7"


class Zone:
    """One structured (ni x nj) snapshot. data[var] is an (nj, ni) array."""

    def __init__(self, title, time, ni, nj, data):
        self.title = title
        self.time = time
        self.ni = ni
        self.nj = nj
        self.data = data

    def __repr__(self):
        return f"Zone({self.title!r}, t={self.time:g}, {self.ni}x{self.nj})"

    def derived(self, name):
        """Return a named variable, computing Mach/velmag on the fly."""
        if name in self.data:
            return self.data[name]
        u, v = self.data["U"], self.data["V"]
        if name.lower() in ("velmag", "speed"):
            return np.sqrt(u**2 + v**2)
        if name.lower() == "mach":
            a = np.sqrt(GAMMA * self.data["P"] / self.data["Density"])
            return np.sqrt(u**2 + v**2) / a
        raise KeyError(f"unknown variable {name!r}; have {list(self.data)} + Mach, velmag")


# ----------------------------------------------------------------------
# ASCII Tecplot (.dat) reader
# ----------------------------------------------------------------------
def read_dat(path):
    variables = []
    zones = []
    zone_meta = None  # (title, time, ni, nj)
    values = []

    def flush():
        nonlocal values, zone_meta
        if zone_meta is None:
            return
        title, time, ni, nj = zone_meta
        arr = np.asarray(values, dtype=float).reshape(nj * ni, len(variables))
        data = {v: arr[:, k].reshape(nj, ni) for k, v in enumerate(variables)}
        zones.append(Zone(title, time, ni, nj, data))
        values = []
        zone_meta = None

    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            up = s.upper()
            if up.startswith("TITLE"):
                continue
            if up.startswith("VARIABLES"):
                variables = re.findall(r'"([^"]+)"', s)
                continue
            if up.startswith("ZONE"):
                flush()
                title = re.search(r'T\s*=\s*"([^"]*)"', s, re.I)
                ni = re.search(r"\bI\s*=\s*(\d+)", s, re.I)
                nj = re.search(r"\bJ\s*=\s*(\d+)", s, re.I)
                tm = re.search(r"SOLUTIONTIME\s*=\s*([0-9.eEdD+-]+)", s, re.I)
                zone_meta = (
                    title.group(1) if title else "",
                    float(tm.group(1).replace("D", "E").replace("d", "e")) if tm else 0.0,
                    int(ni.group(1)) if ni else 0,
                    int(nj.group(1)) if nj else 0,
                )
                continue
            values.extend(float(tok) for tok in s.split())
    flush()
    return zones


# ----------------------------------------------------------------------
# Binary Tecplot (.plt, TDV112) reader
# ----------------------------------------------------------------------
def _read_i32(f):
    return struct.unpack("<i", f.read(4))[0]


def _read_f32(f):
    return struct.unpack("<f", f.read(4))[0]


def _read_f64(f):
    return struct.unpack("<d", f.read(8))[0]


def _read_str(f):
    """Header strings are int32 per character, null-terminated."""
    chars = []
    while True:
        c = _read_i32(f)
        if c == 0:
            return "".join(chars)
        chars.append(chr(c))


def read_plt(path):
    with open(path, "rb") as f:
        magic = f.read(8)
        if magic != b"#!TDV112":
            raise ValueError(f"{path}: not a TDV112 binary plt file (magic={magic!r})")
        assert _read_i32(f) == 1, "unexpected byte order"
        _read_i32(f)  # file type (0 = FULL)
        _read_str(f)  # title
        nvar = _read_i32(f)
        names = [_read_str(f) for _ in range(nvar)]

        headers = []
        while True:
            marker = _read_f32(f)
            if abs(marker - 357.0) < 0.5:  # end of header
                break
            assert abs(marker - 299.0) < 0.5, f"bad zone marker {marker}"
            zname = _read_str(f)
            _read_i32(f)  # parent zone
            _read_i32(f)  # strand id
            time = _read_f64(f)
            _read_i32(f)  # not used
            ztype = _read_i32(f)
            assert ztype == 0, "only ORDERED zones supported"
            if _read_i32(f) == 1:  # var location specified per variable
                for _ in range(nvar):
                    _read_i32(f)
            _read_i32(f)  # raw local face neighbors
            _read_i32(f)  # misc face neighbor connections
            ni, nj, nk = _read_i32(f), _read_i32(f), _read_i32(f)
            while _read_i32(f) == 1:  # auxiliary name/value pairs
                _read_str(f)
                _read_i32(f)
                _read_str(f)
            headers.append((zname, time, ni, nj, nk))

        zones = []
        for zname, time, ni, nj, nk in headers:
            marker = _read_f32(f)
            assert abs(marker - 299.0) < 0.5, f"bad data marker {marker}"
            fmts = [_read_i32(f) for _ in range(nvar)]
            if _read_i32(f) == 1:  # passive variables
                for _ in range(nvar):
                    _read_i32(f)
            if _read_i32(f) == 1:  # variable sharing
                for _ in range(nvar):
                    _read_i32(f)
            _read_i32(f)  # connectivity sharing zone
            for _ in range(nvar):
                _read_f64(f), _read_f64(f)  # min, max
            npts = ni * nj * nk
            data = {}
            for name, fmt in zip(names, fmts):
                dtype = {1: "<f4", 2: "<f8"}[fmt]
                raw = np.frombuffer(f.read(npts * int(dtype[-1])), dtype=dtype)
                data[name] = raw.astype(float).reshape(nj, ni)
            zones.append(Zone(zname, time, ni, nj, data))
        return zones


def read_tecplot(path):
    with open(path, "rb") as f:
        magic = f.read(5)
    return read_plt(path) if magic == b"#!TDV" else read_dat(path)


# ----------------------------------------------------------------------
# Plotting
# ----------------------------------------------------------------------
def plot_zone(zone, var="P", out=None, cmap="Blues", title=None):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x, y = zone.data["X"], zone.data["Y"]
    field = zone.derived(var)

    fig, ax = plt.subplots(figsize=(9, 4.5), dpi=150)
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    pm = ax.pcolormesh(x, y, field, cmap=cmap, shading="gouraud")
    cb = fig.colorbar(pm, ax=ax, label=var)
    cb.ax.yaxis.label.set_color(INK_2)
    cb.ax.tick_params(colors=MUTED)
    ax.set_aspect("equal")
    ax.set_xlabel("x", color=INK_2)
    ax.set_ylabel("y", color=INK_2)
    ax.tick_params(colors=MUTED)
    for s in ax.spines.values():
        s.set_color(BASELINE)
    ttl = title or f"{var}  —  {zone.title}  (t = {zone.time:g})"
    ax.set_title(ttl, color=INK)
    fig.tight_layout()
    if out:
        fig.savefig(out, facecolor=SURFACE)
        print(f"wrote {out}")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", help=".dat (ASCII Tecplot) or .plt (TDV112 binary)")
    ap.add_argument("--var", default="P", help="variable to plot (incl. Mach, velmag)")
    ap.add_argument("--zone", type=int, default=-1, help="zone index (default: last)")
    ap.add_argument("--out", default=None, help="output PNG (default: <file>_<var>.png)")
    ap.add_argument("--cmap", default="Blues")
    ap.add_argument("--list", action="store_true", help="list zones and exit")
    args = ap.parse_args()

    zones = read_tecplot(args.file)
    if not zones:
        sys.exit(f"no zones found in {args.file}")
    if args.list:
        for k, z in enumerate(zones):
            print(f"[{k}] {z}")
        return
    zone = zones[args.zone]
    out = args.out or re.sub(r"\.(dat|plt)$", "", args.file) + f"_{args.var}.png"
    plot_zone(zone, var=args.var, out=out, cmap=args.cmap)


if __name__ == "__main__":
    main()

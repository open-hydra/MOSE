"""Write a MOSE initial condition (INPUT/ic.tec) from a Cantera free-flame profile.

The Cantera profile is shifted so that its T = 1500 K point sits at x0 on the MOSE grid; upstream of the
Cantera domain the unburnt state is held, downstream the last burnt state. Cell-centred values are linearly
interpolated at the MOSE cell centres. The node coordinates and the header layout are copied from a template
ic.tec written by ATLAS (same mesh), so only the cell data change.

The template is the initial condition ATLAS ICB writes from the [ICB-Block1] sections of input.ini (the two-zone
unburnt/burnt step); this script replaces its cell data with the Cantera flame. From the case folder:

    python reference/make_ic.py reference/flame_phi_1.0.csv INPUT/ic.tec INPUT/phase.txt INPUT/ic.tec 0.15

Usage: python make_ic.py <cantera.csv> <template ic.tec> <phase.txt> <out ic.tec> [x0=0.15]
"""
import re
import sys

import numpy as np
import pandas as pd

csv, template, phase, outp = sys.argv[1:5]
x0 = float(sys.argv[5]) if len(sys.argv) > 5 else 0.15

species = [ln.split()[0] for ln in open(phase).read().splitlines()[1:] if ln.strip()]
ref = pd.read_csv(csv)
T = ref["T"].to_numpy()
i = np.argmax(T >= 1500.0)
xf = np.interp(1500.0, T[i - 1:i + 1], ref["x"].to_numpy()[i - 1:i + 1])
xs = ref["x"].to_numpy() - xf + x0

lines = open(template).read().splitlines(keepends=True)
head, k = [], 0
while not re.match(r"\s*[-+0-9.]", lines[k]):
    head.append(lines[k])
    k += 1
h = "".join(head)
I = int(re.search(r"I\s*=\s*(\d+)", h).group(1))
J = int(re.search(r"J\s*=\s*(\d+)", h).group(1))
K = int(re.search(r"K\s*=\s*(\d+)", h).group(1))
nn, nc = I * J * K, (I - 1) * max(J - 1, 1) * max(K - 1, 1)
names = h.split("ZONE")[0].split("=", 1)[1].split()
assert names[:3] == ["x", "y", "z"] and names[-4:] == ["u", "v", "w", "p"], names
assert len(names) - 7 == len(species), (len(names), len(species))
assert nc == I - 1, "1-D mesh with one cell in j and k expected"

nums = " ".join(ln for ln in lines[k:] if re.match(r"\s*[-+0-9.]", ln)).replace("D", "E").split()
coords = np.array(nums[:3 * nn], dtype=float)
xn = coords[:I]
xc = 0.5 * (xn[:-1] + xn[1:])


def at(col):
    return np.interp(xc, xs, ref[col].to_numpy())  # constant extrapolation at both ends


rho = at("rho")
Y = np.array([at(f"Y_{sp}") for sp in species])
Y = np.clip(Y, 0.0, None)
Y /= Y.sum(0)
cells = [rho * Y[s] for s in range(len(species))] + [at("u"), np.zeros(nc), np.zeros(nc), at("p")]

with open(outp, "w") as fh:
    fh.write(h if h.endswith("\n") else h + "\n")
    for b in range(3):
        blk = coords[b * nn:(b + 1) * nn]
        for j in range(0, nn, 5):
            fh.write(" ".join(f"{v: .15E}" for v in blk[j:j + 5]) + "\n")
    for arr in cells:
        for j in range(0, nc, 5):
            fh.write(" ".join(f"{v: .15E}" for v in arr[j:j + 5]) + "\n")
print(f"wrote {outp}: flame (T=1500 K) at x = {x0} m, Cantera x_f = {xf:.6f} m, {nc} cells, "
      f"u_in = {cells[-4][0]:.6f} m/s, T_max(ref) = {T.max():.2f} K")

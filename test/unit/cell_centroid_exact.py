"""Exact 24-tetrahedron centroids and volumes of the cells of the unit check CellCentroid (test/unit/cell_centroid_check.f90).

The cell is bounded by its six faces, each split into four triangles about the mean of its four nodes; its volume and
centroid are the sums over the 24 tetrahedra between those triangles and the mean of the eight nodes (Cell_Centroid24 of
MOSE_Lib_Cut, the definition of the cut-overlap preprocessor for the position of a whole cell). Computed here in rational
arithmetic from the binary64 nodes, as cell_volume_exact.py computes the volumes of CellVolume. The four cells are the
pinned cells of the cut-overlap preprocessor, with their nodes as it writes them (the wedge from the decimals of the cosine
and sine of 2.5 degrees, not from cos and sin):
  cube     corner (a, b, c) at (a, b, c): the centroid is the node mean (the convention);
  sheared  corner at (1 if a = 1 else b/2 + c/4, b, c): centroid (2/3, 13/30, 7/15), volume 5/8; node mean 9.05e-2 h away;
  wedge    corner at (a, (1 + b) C, (2c - 1)(1 + b) S): centroid (1/2, 14/9 C, 0), volume 3 C S; node mean 1.09e-1 h away;
  warped   the cube with corner (1, 1, 1) at (1, 1, 1.5): centroid (14/27, 14/27, 491/864), volume 9/8; the trilinear
           centroid (int x det J / V) 3.7e-4 h away.
Nodes in the numbering of Compute_Metric_Tensor, N(1 + 4 a + 2 b + c) at the corner (a, b, c) along (i, j, k). Standard
library only.

    python3 cell_centroid_exact.py      prints the data block of cell_centroid_check.f90
"""
import itertools
from decimal import Decimal, getcontext
from fractions import Fraction as Fr

C, S = 9.9904822158185780E-01, 4.3619387365336000E-02
FACES = [(1, 2, 4, 3), (5, 7, 8, 6), (1, 5, 6, 2), (3, 4, 8, 7), (1, 3, 7, 5), (2, 6, 8, 4)]


def cells():
    corner = {
        'cube': lambda a, b, c: (a, b, c),
        'sheared': lambda a, b, c: (1.0 if a == 1 else b / 2 + c / 4, b, c),
        'wedge': lambda a, b, c: (float(a), (1 + b) * C, (2 * c - 1) * (1 + b) * S),
        'warped': lambda a, b, c: (1.0, 1.0, 1.5) if (a, b, c) == (1, 1, 1) else (a, b, c),
    }
    out = []
    for name, f in corner.items():
        N = {}
        for a, b, c in itertools.product((0, 1), repeat=3):
            N[1 + 4 * a + 2 * b + c] = [float(v) for v in f(a, b, c)]
        out.append((name, N))
    return out


def centroid24(N):
    q = {k: [Fr(v) for v in x] for k, x in N.items()}
    c0 = [sum(q[k][m] for k in q) / 8 for m in range(3)]

    def sub(a, b):
        return [a[m] - b[m] for m in range(3)]

    def cross(a, b):
        return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]

    V = Fr(0)
    M = [Fr(0)] * 3
    for f in FACES:
        fm = [sum(q[n][m] for n in f) / 4 for m in range(3)]
        for e in range(4):
            a, b = q[f[e]], q[f[(e + 1) % 4]]
            v = sum(x * y for x, y in zip(sub(fm, c0), cross(sub(a, c0), sub(b, c0)))) / 6
            V += v
            M = [M[m] + v * (c0[m] + fm[m] + a[m] + b[m]) / 4 for m in range(3)]
    return abs(V), [M[m] / V for m in range(3)]


def dec(fr, digits=25):
    if fr == 0:
        return "0.0"
    getcontext().prec = digits + 5
    return format(Decimal(fr.numerator) / Decimal(fr.denominator), f".{digits - 1}e")


def lit(x):
    return repr(float(x)) + "_R8"


if __name__ == "__main__":
    for c, (name, N) in enumerate(cells(), 1):
        V, x = centroid24(N)
        print(f"  names({c}) = '{name}'")
        for k in range(1, 9):
            print(f"  nodes(:,{k},{c}) = [ {lit(N[k][0])}, {lit(N[k][1])}, {lit(N[k][2])} ]")
        print(f"  x24(:,{c}) = [ {dec(x[0])}_R8, {dec(x[1])}_R8, {dec(x[2])}_R8 ]")
        print(f"  v24({c}) = {dec(V)}_R8")

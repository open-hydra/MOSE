"""Inputs of the Cut.KnownAnswer test: a cut-overlap pair whose geometry is known in closed form.

Block 1 (G, the cut block) is the cube [0, 1]^3 in N^3 cubic cells; block 2 (H, the owner) is the cube [LO, HI]^3 in NH^3
cubic cells, inside G, finer than it (h_H / h_G = 0.64 for the default box). Every face is plane and parallel to two axes, so the open volume
of a cell of G, its open faces and the pieces (the part of a boundary face of H inside a cell of G) are products of
intervals. The script writes, as the preprocessor writes them:
  INPUT/ic.tec   the two blocks (nodes; a uniform state, which the check replaces);
  INPUT/bc.txt   the faces of G extrapolated (400), those of H cut-overlap (105), each ghost cell of H with one donor, the
                 cell of G that contains its centre, or the nearest one (a group by its holder), weight 1;
  INPUT/cut.txt  CUT 1, the pair, the cells of G that are cut or retired and the partners of the groups, the faces of the
                 cut cells whose open part is not the whole face (those next to a retired cell closed), the pieces and the
                 retired cells with their eight donors of H, trilinear in the centres of the cells of H;
  INPUT/positions.txt  not a file of the preprocessor: for every cell of both blocks (block i j k x y z), the position it
                 stands for, in closed form: the centre of a whole cell, the centroid of the open part of a cut cell,
                 the volume-weighted centroid of the two members of a group (the check samples the fields there and
                 compares the positions MOSE computes).
A cut cell is small when its open fraction is below 0.5 - 1e-12 (the preprocessor's rule: a fraction of 0.5 up to
round-off is not small); a small cell joins the face neighbour, not retired and not small, farthest along the sum of its
piece vectors. The counts the check reads back, for the default box: 448 active, 56 cut, 8 retired cells of G, 24
groups, 384 pieces, 132 listed faces of which 24 closed; closure of every cut cell within 1e-14 h^2.

Usage (from the folder that receives INPUT/):  python3 -B make_case.py [options]
  --box LO HI           the box of H (default 0.3 0.7); 0.3125 0.6875 puts the faces of H on mid-planes of the cells of
                        G, so that the cut cells next to a face of H are open by exactly one half and in no group
  --scale-open I J K S  cut.txt gives the cell (I, J, K) of G (from 1) the open volume S times its own (repeatable)
  --pair I J K I2 J2 K2 cut.txt puts the two cells in one group of their own (repeatable)
  --group-ids FIRST STEP  the group ids of cut.txt are FIRST, FIRST + STEP, ... (default 1 1), as in a file that holds
                        part of the groups of a mesh numbered over the whole mesh
  --bc CODE             the code of the faces of G (default 400; 300 closes the box with slip walls)
  --cells NG NH         the cells of G and of H per side (default 8 5)
  --state NAME          the state of ic.tec, at the position of each cell (default uniform): uniform (rest), oblique
                        (a uniform flow along (3, 2, 1)), contact (rho = 1.3 + 1.1 x - 0.7 y + 0.5 z, uniform flow and
                        pressure), contact-z (rho = 1.3 + 0.5 z, a uniform flow along z and pressure), bump (a smooth
                        bump of density and pressure at rest about the centre of the box),
                        jump (rho 1.2 below x = 0.5, 0.12 above, a uniform flow along x and pressure)
The options but --box, --group-ids, --bc, --state and --cells write files the preprocessor does not write: inputs of the
checks of the reader.
"""
import argparse
import itertools
import math
import os

_ap = argparse.ArgumentParser()
_ap.add_argument("--box", nargs=2, type=float, default=[0.3, 0.7])
_ap.add_argument("--scale-open", nargs=4, action="append", default=[])
_ap.add_argument("--pair", nargs=6, type=int, action="append", default=[])
_ap.add_argument("--group-ids", nargs=2, type=int, default=[1, 1])
_ap.add_argument("--bc", type=int, default=400)
_ap.add_argument("--cells", nargs=2, type=int, default=[8, 5])
_ap.add_argument("--state", default="uniform", choices=["uniform", "oblique", "contact", "contact-z", "bump", "jump"])
ARGS = _ap.parse_args()
SCALE = {(int(i) - 1, int(j) - 1, int(k) - 1): float(s) for i, j, k, s in ARGS.scale_open}

N = ARGS.cells[0]         # cells of G per side
LO, HI = ARGS.box         # the box of H
NH = ARGS.cells[1]        # cells of H per side
SMALL = 0.5 - 1.0e-12     # a cut cell below this open fraction is small
HG = 1.0 / N
HH = (HI - LO) / NH
RHO, P = 1.2, 1.0e5       # the state of ic.tec


def ov(a0, a1, b0, b1):
    return max(0.0, min(a1, b1) - max(a0, b0))


def gnode(i):
    return i * HG


def hnode(m):
    return LO + m * HH


# ---- cells of G (0-based keys): volume, open volume, open centroid
cells = {}
for i, j, k in itertools.product(range(N), repeat=3):
    x0 = [gnode(i), gnode(j), gnode(k)]
    x1 = [gnode(i + 1), gnode(j + 1), gnode(k + 1)]
    cov = [ov(x0[d], x1[d], LO, HI) for d in range(3)]
    V = HG ** 3
    Vc = cov[0] * cov[1] * cov[2]
    c = dict(V=V, Vo=V - Vc, x0=x0, x1=x1)
    cl = [max(x0[d], LO) for d in range(3)]
    ch = [min(x1[d], HI) for d in range(3)]
    mfull = [V * 0.5 * (x0[d] + x1[d]) for d in range(3)]
    mcov = [Vc * 0.5 * (cl[d] + ch[d]) if Vc > 0 else 0.0 for d in range(3)]
    c['xc'] = [(mfull[d] - mcov[d]) / c['Vo'] if c['Vo'] > 0 else 0.5 * (x0[d] + x1[d]) for d in range(3)]
    c['mid'] = [0.5 * (x0[d] + x1[d]) for d in range(3)]
    cells[(i, j, k)] = c

# ---- pieces: every boundary face of H (d, side) cut into its NH^2 faces, each intersected with the cells of G; area vector
#      out of H, centroid; a plane on a node plane of G belongs to the cell above it
pieces = []
for d in range(3):
    t = [e for e in range(3) if e != d]
    for side, xs in ((0, hnode(0)), (1, hnode(NH))):
        nrm = -1.0 if side == 0 else 1.0
        for a, b in itertools.product(range(NH), repeat=2):
            f0 = {t[0]: (hnode(a), hnode(a + 1)), t[1]: (hnode(b), hnode(b + 1))}
            for key, c in cells.items():
                x0, x1 = c['x0'], c['x1']
                if not (x0[d] <= xs < x1[d]):
                    continue
                w0 = ov(f0[t[0]][0], f0[t[0]][1], x0[t[0]], x1[t[0]])
                w1 = ov(f0[t[1]][0], f0[t[1]][1], x0[t[1]], x1[t[1]])
                if w0 * w1 <= 0:
                    continue
                S = [0.0, 0.0, 0.0]
                S[d] = nrm * w0 * w1
                xp = [0.0, 0.0, 0.0]
                xp[d] = xs
                for e in t:
                    xp[e] = 0.5 * (max(f0[e][0], x0[e]) + min(f0[e][1], x1[e]))
                hc = [0, 0, 0]
                hc[d] = 1 if side == 0 else NH
                hc[t[0]], hc[t[1]] = a + 1, b + 1
                hf = 2 * d + 1 + side
                pieces.append(dict(g=key, S=S, xp=xp, h=hc, hf=hf))
by_cell = {}
for p in pieces:
    by_cell.setdefault(p['g'], []).append(p)

# ---- classes: 2 retired (nothing open, no piece), 1 cut (a piece, or part of the volume open), 0 active
for key, c in cells.items():
    if c['Vo'] <= 1e-13 * c['V'] and key not in by_cell:
        c['cls'] = 2
    elif key in by_cell or c['Vo'] < c['V'] * (1 - 1e-15):
        c['cls'] = 1
    else:
        c['cls'] = 0

# ---- groups
group = {}
ng = 0
for key in sorted(cells, key=lambda q: (q[2], q[1], q[0])):
    c = cells[key]
    if c['cls'] != 1 or c['Vo'] / c['V'] >= SMALL:
        continue
    sp = [sum(p['S'][d] for p in by_cell.get(key, [])) for d in range(3)]
    best = None
    for d in range(3):
        for s in (-1, 1):
            nb = list(key)
            nb[d] += s
            nb = tuple(nb)
            if nb not in cells or cells[nb]['cls'] == 2 or cells[nb]['Vo'] / cells[nb]['V'] < SMALL:
                continue
            score = s * sp[d]
            if best is None or score > best[0]:
                best = (score, nb)
    assert best is not None, f"cell {key}: no partner"
    assert best[1] not in group, f"cell {key}: partner {best[1]} already in a group"
    ng += 1
    group[key] = ng
    group[best[1]] = ng
for pr in ARGS.pair:
    a, b = tuple(v - 1 for v in pr[:3]), tuple(v - 1 for v in pr[3:])
    assert a in cells and b in cells and a not in group and b not in group, f"pair {pr}"
    ng += 1
    group[a] = ng
    group[b] = ng


def holder(key):
    """The cell that stands for key in a stencil or a record: the lowest (k, j, i) member of its group, or itself."""
    if key not in group:
        return key
    g = group[key]
    return min((q for q in group if group[q] == g), key=lambda q: (q[2], q[1], q[0]))


# ---- faces of the cut cells whose open part is not the whole face: area vector along +d, centroid of the open part
faces = {}
for key, c in cells.items():
    if c['cls'] != 1:
        continue
    for d in range(3):
        for s in (0, 1):
            n = list(key)
            n[d] += s                        # face index: between the cells n - 1 and n (0-based) along d
            fk = (d, tuple(n))
            if fk in faces:
                continue
            xs = gnode(n[d])
            t = [e for e in range(3) if e != d]
            x0, x1 = c['x0'], c['x1']
            full = HG * HG
            cfull = [0.5 * (x0[e] + x1[e]) for e in t]
            if LO < xs < HI:
                cw = [ov(x0[e], x1[e], LO, HI) for e in t]
                cov = cw[0] * cw[1]
                ccov = [0.5 * (max(x0[e], LO) + min(x1[e], HI)) for e in t]
            else:
                cov, ccov = 0.0, cfull
            nb = list(key)
            nb[d] += (1 if s else -1)
            nb = tuple(nb)
            closed = nb in cells and cells[nb]['cls'] == 2
            A = 0.0 if closed else full - cov
            if abs(A - full) < 1e-15 and not closed:
                continue
            xf = [0.0, 0.0, 0.0]
            xf[d] = xs
            for q, e in enumerate(t):
                xf[e] = cfull[q] if closed or A <= 0 else (full * cfull[q] - cov * ccov[q]) / A
            Sv = [0.0, 0.0, 0.0]
            Sv[d] = A
            faces[fk] = (Sv, xf)

# ---- closure of every cut cell: open faces outward minus the pieces
worst = 0.0
for key, c in cells.items():
    if c['cls'] != 1:
        continue
    so = [0.0, 0.0, 0.0]
    for d in range(3):
        for s in (0, 1):
            n = list(key)
            n[d] += s
            fk = (d, tuple(n))
            v = faces[fk][0][d] if fk in faces else HG * HG
            so[d] += v if s == 1 else -v
    sp = [sum(p['S'][d] for p in by_cell.get(key, [])) for d in range(3)]
    worst = max(worst, math.sqrt(sum((so[d] - sp[d]) ** 2 for d in range(3))) / HG ** 2)
assert worst < 1e-14, worst


def hcentre(m):
    return LO + (m + 0.5) * HH


def trilinear_h(x):
    """The eight cells of H (1-based) around the point x and their trilinear weights in the centres of the cells."""
    idx, wts = [], []
    for d in range(3):
        m0 = int(math.floor((x[d] - LO) / HH - 0.5))
        m0 = max(0, min(NH - 2, m0))
        tt = (x[d] - hcentre(m0)) / HH
        idx.append((m0, m0 + 1))
        wts.append((1.0 - tt, tt))
    out = []
    for a, b, c in itertools.product((0, 1), repeat=3):
        out.append(((idx[0][a] + 1, idx[1][b] + 1, idx[2][c] + 1), wts[0][a] * wts[1][b] * wts[2][c]))
    return out


def state(x):
    """rho, u, v, w, p of --state at the point x"""
    if ARGS.state == "oblique":
        return [RHO, 60.0, 40.0, 20.0, P]
    if ARGS.state == "contact":
        return [1.3 + 1.1 * x[0] - 0.7 * x[1] + 0.5 * x[2], 60.0, 30.0, 15.0, P]
    if ARGS.state == "contact-z":
        return [1.3 + 0.5 * x[2], 0.0, 0.0, 40.0, P]
    if ARGS.state == "bump":
        f = 0.2 * math.exp(-sum((x[d] - 0.5) ** 2 for d in range(3)) / 0.15 ** 2)
        return [RHO * (1.0 + f), 0.0, 0.0, 0.0, P * (1.0 + 1.4 * f)]
    if ARGS.state == "jump":
        return [RHO if x[0] < 0.5 else 0.1 * RHO, 60.0, 0.0, 0.0, P]
    return [RHO, 0.0, 0.0, 0.0, P]


def write_tec(path):
    blocks = [(N, gnode), (NH, hnode)]
    with open(path, "w") as f:
        f.write(' VARIABLES ="x" "y" "z" "rho1" "u" "v" "w" "p"\n')
        for b, (n, node) in enumerate(blocks, 1):
            f.write(f" ZONE  T = B{b}, I={n + 1}, J={n + 1}, K={n + 1}, DATAPACKING=BLOCK, "
                    "VARLOCATION=([1-3]=NODAL,[4-8]=CELLCENTERED), SOLUTIONTIME=0.0\n")
            for axis in range(3):
                f.write("".join(f" {node((i, j, k)[axis]):.17E}\n"
                                for k in range(n + 1) for j in range(n + 1) for i in range(n + 1)))
            if ARGS.state == "uniform":
                for v in (RHO, 0.0, 0.0, 0.0, P):
                    f.write(f" {v:.17E}\n" * (n ** 3))
                continue
            vals = [state(position(b, (i, j, k))) for k in range(n) for j in range(n) for i in range(n)]
            for q in range(5):
                f.write("".join(f" {s[q]:.17E}\n" for s in vals))


def rec(b, i, j, k, face, t):
    return f"{b:8d}{i:8d}{j:8d}{k:8d}{face:8d}{t:8d}\n"


def face_cells(n, face):
    if face <= 2:
        return [(1 if face == 1 else n, j, k) for k in range(1, n + 1) for j in range(1, n + 1)]
    if face <= 4:
        return [(i, 1 if face == 3 else n, k) for k in range(1, n + 1) for i in range(1, n + 1)]
    return [(i, j, 1 if face == 5 else n) for j in range(1, n + 1) for i in range(1, n + 1)]


def write_bc(path):
    rows = []
    for face in range(1, 7):
        for (i, j, k) in face_cells(N, face):
            rows.append(rec(1, i, j, k, face, ARGS.bc))
    for face in range(1, 7):
        d = (face - 1) // 2
        sgn = -1.0 if face % 2 == 1 else 1.0
        for (i, j, k) in face_cells(NH, face):
            rows.append(rec(2, i, j, k, face, 105))
            rows.append(f"{1:8d}{1:8d}\n")
            for layer in (1, 2):
                x = [hcentre(i - 1), hcentre(j - 1), hcentre(k - 1)]
                x[d] += sgn * layer * HH
                g = tuple(min(N - 1, max(0, int(math.floor(x[e] / HG)))) for e in range(3))
                assert cells[g]['cls'] != 2
                h = holder(g)
                rows.append(f"{1:8d}{h[0] + 1:8d}{h[1] + 1:8d}{h[2] + 1:8d}{1.0:24.16E}\n")
    with open(path, "w") as f:
        f.write("".join(rows))


def write_cut(path):
    out = ["CUT 1\n", "# closed-form pair of the known-answer check of MOSE\n"]
    out.append(f"PAIRS {1:8d}\n")
    out.append(f"{2:8d}{1:8d}{HH / HG:24.16E}{0:8d}\n")
    listed = [key for key in sorted(cells, key=lambda q: (q[2], q[1], q[0]))
              if cells[key]['cls'] != 0 or key in group]
    out.append(f"CELLS {len(listed):8d}\n")
    for key in listed:
        c = cells[key]
        if c['cls'] == 1:
            vol, xc = c['Vo'] * SCALE.get(key, 1.0), c['xc']
        elif c['cls'] == 2:
            vol, xc = 0.0, c['mid']
        else:
            vol, xc = c['V'], c['mid']
        out.append(f"{1:8d}{key[0] + 1:8d}{key[1] + 1:8d}{key[2] + 1:8d}{c['cls']:8d}{file_gid(key):8d}"
                   f"{vol:24.16E}{xc[0]:24.16E}{xc[1]:24.16E}{xc[2]:24.16E}\n")
    out.append(f"FACES {len(faces):8d}\n")
    for (d, n) in sorted(faces, key=lambda q: (q[0], q[1][2], q[1][1], q[1][0])):
        S, xf = faces[(d, n)]
        idx = [n[e] + 1 for e in range(3)]
        idx[d] = n[d]
        out.append(f"{1:8d}{d + 1:8d}{idx[0]:8d}{idx[1]:8d}{idx[2]:8d}"
                   + "".join(f"{v:24.16E}" for v in S + xf) + "\n")
    out.append(f"PIECES {len(pieces):8d}\n")
    for p in pieces:
        g = p['g']
        out.append(f"{2:8d}{p['h'][0]:8d}{p['h'][1]:8d}{p['h'][2]:8d}{p['hf']:8d}"
                   f"{1:8d}{g[0] + 1:8d}{g[1] + 1:8d}{g[2] + 1:8d}"
                   + "".join(f"{v:24.16E}" for v in p['S'] + p['xp']) + "\n")
    retired = [key for key in sorted(cells, key=lambda q: (q[2], q[1], q[0])) if cells[key]['cls'] == 2]
    out.append(f"RETIRED {len(retired):8d}\n")
    for key in retired:
        don = trilinear_h(cells[key]['mid'])
        out.append(f"{1:8d}{key[0] + 1:8d}{key[1] + 1:8d}{key[2] + 1:8d}{len(don):8d}\n")
        for (hi, hj, hk), w in don:
            out.append(f"{2:8d}{hi:8d}{hj:8d}{hk:8d}{w:24.16E}\n")
    with open(path, "w") as f:
        f.write("".join(out))


def file_gid(key):
    """The group id cut.txt gives the cell key, 0 for none."""
    if key not in group:
        return 0
    return ARGS.group_ids[0] + ARGS.group_ids[1] * (group[key] - 1)


def position(b, key):
    """The position the cell key (0-based) of block b (1 G, 2 H) stands for, in closed form."""
    if b == 2:
        return [hcentre(m) for m in key]
    c = cells[key]
    if key in group:
        mem = [q for q in group if group[q] == group[key]]
        vol = [cells[q]['Vo'] * SCALE.get(q, 1.0) if cells[q]['cls'] == 1 else cells[q]['V'] for q in mem]
        xs = [cells[q]['xc'] if cells[q]['cls'] == 1 else cells[q]['mid'] for q in mem]
        return [(vol[0] * xs[0][d] + vol[1] * xs[1][d]) / (vol[0] + vol[1]) for d in range(3)]
    return c['xc'] if c['cls'] == 1 else c['mid']


def write_positions(path):
    rows = []
    for b, n in ((1, N), (2, NH)):
        for k, j, i in itertools.product(range(n), repeat=3):
            x = position(b, (i, j, k))
            rows.append(f"{b:8d}{i + 1:8d}{j + 1:8d}{k + 1:8d}" + "".join(f"{v:24.16E}" for v in x) + "\n")
    with open(path, "w") as f:
        f.write("".join(rows))


if __name__ == "__main__":
    os.makedirs("INPUT", exist_ok=True)
    for name in ("ic.tec", "bc.txt", "cut.txt", "positions.txt"):
        if os.path.lexists(os.path.join("INPUT", name)):
            os.remove(os.path.join("INPUT", name))
    write_tec("INPUT/ic.tec")
    write_bc("INPUT/bc.txt")
    write_cut("INPUT/cut.txt")
    write_positions("INPUT/positions.txt")
    cnt = [sum(1 for c in cells.values() if c['cls'] == q) for q in (0, 1, 2)]
    print(f"cells of G active/cut/retired {cnt[0]}/{cnt[1]}/{cnt[2]}, groups {ng}, pieces {len(pieces)}, "
          f"listed faces {len(faces)} ({sum(1 for v in faces.values() if v[0] == [0.0, 0.0, 0.0])} closed), "
          f"closure {worst:.1e} h^2")

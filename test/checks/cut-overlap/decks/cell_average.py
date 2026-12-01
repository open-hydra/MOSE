#!/usr/bin/env python3
"""The vortex tube of Cut.Order (make_deck.py's state vortexo) measured two ways, per region of the pair against the one
block as check_cut.py order pairs them:
  point    rho at the position each cell stands for against the exact vortex there (check_cut.py order's measure);
  average  rho against the exact vortex averaged over the volume the cell's value stands for: a whole hexahedron (Gauss
           4 x 4 x 4 on its trilinear map) for the owner's cells, the whole cells of G and the one block's; for a cut
           cell its open part, the hexahedron minus its part inside H (H's box clipped exactly against the cell's cube,
           tetrahedra from the clipped polyhedron's vertex mean, collapsed Gauss 5 x 5 x 5); for a group the union of
           its two members.
The scheme's value is a cell average to second order, and the point value of a smooth field differs from its average by
h^2 / 24 of its Laplacian: at the finest levels that is of the size of the errors measured. The clipped open volumes are
printed against the cut file's (V_open). L1 weighted by each cell's own open volume. Prints only: the verdict of
Cut.Order is check_cut.py order's.
usage: cell_average.py <pair case> <one-block case> <r>      (A20 and G1 in the periodic cube; numpy)"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_cut as cc  # noqa: E402
import make_deck as md  # noqa: E402

GL4 = np.polynomial.legendre.leggauss(4)
GL5 = np.polynomial.legendre.leggauss(5)


def rho_exact(x, t):
    """rho of the periodic vortex tube from (0.5, 0.5) at the points x (..., 3) and time t (make_deck.vortex)"""
    xc = 0.5 + md.VINF[0] * md.US * t
    yc = 0.5 + md.VINF[1] * md.US * t
    X = (np.mod(x[..., 0] - xc + 0.5, 1.0) - 0.5) / md.VR
    Y = (np.mod(x[..., 1] - yc + 0.5, 1.0) - 0.5) / md.VR
    ex = np.exp(0.5 * (1.0 - X * X - Y * Y))
    Tt = 1.0 - (md.GAMMA - 1.0) * md.VBETA ** 2 / (8.0 * md.GAMMA * md.PI ** 2) * ex * ex
    return Tt ** (1.0 / (md.GAMMA - 1.0))


def read_nodes(path):
    """{block: array (nk+1, nj+1, ni+1, 3)} of the node coordinates of a Tecplot file of make_deck.write_mesh"""
    with open(path) as f:
        lines = f.read().split('\n')
    zones, cur = [], None
    for l in lines[1:]:
        s = l.strip()
        if s.startswith('ZONE'):
            d = {key: int(s.split(' %s=' % key)[1].split(',')[0]) for key in ('I', 'J', 'K')}
            cur = [d, []]
            zones.append(cur)
        elif s and cur is not None and (s[0].isdigit() or s[0] in '+-.'):
            cur[1].append(s)
    out = {}
    for b, (d, rows) in enumerate(zones, 1):
        ni, nj, nk = d['I'], d['J'], d['K']
        nn = ni * nj * nk
        vals = np.array(' '.join(rows).split()[:3 * nn], dtype=float)
        out[b] = np.stack([vals[q * nn:(q + 1) * nn].reshape(nk, nj, ni) for q in range(3)], axis=-1)
    return out


def cells_of(nodes, keys):
    """the nodes (n, 2, 2, 2, 3) of the cells keys (b, i, j, k), indexed along i, j, k"""
    out = np.empty((len(keys), 2, 2, 2, 3))
    for q, (b, i, j, k) in enumerate(keys):
        nd = nodes[b]
        for a in (0, 1):
            for bb in (0, 1):
                for c in (0, 1):
                    out[q, a, bb, c] = nd[k - 1 + c, j - 1 + bb, i - 1 + a]
    return out


def hex_int(N, t):
    """the integrals of rho and of 1 over the hexahedra N (n, 2, 2, 2, 3)"""
    p, w = GL4
    p = 0.5 * (p + 1.0)
    w = 0.5 * w
    I = np.zeros(N.shape[0])
    V = np.zeros(N.shape[0])
    dL = (-1.0, 1.0)
    for s, ws in zip(p, w):
        for u, wu in zip(p, w):
            for v, wv in zip(p, w):
                L = ((1 - s, s), (1 - u, u), (1 - v, v))
                x = sum(L[0][i] * L[1][j] * L[2][k] * N[:, i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1))
                Js = sum(dL[i] * L[1][j] * L[2][k] * N[:, i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1))
                Ju = sum(L[0][i] * dL[j] * L[2][k] * N[:, i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1))
                Jv = sum(L[0][i] * L[1][j] * dL[k] * N[:, i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1))
                ww = ws * wu * wv * np.abs(np.einsum('ni,ni->n', Js, np.cross(Ju, Jv)))
                I += ww * rho_exact(x, t)
                V += ww
    return I, V


def owner_planes(r):
    """the six planes (n, d) of H of A20 at level r, H = {n . x <= d for all six}"""
    c, L, ax = md.a20_owner(r)
    pl = []
    for a in range(3):
        n = np.array(ax[a])
        nc = float(n @ np.array(c))
        pl.append((n, nc + L[a] / 2.0))
        pl.append((-n, -nc + L[a] / 2.0))
    return pl


def cube_faces(lo, hi):
    v = [np.array([[lo[0], hi[0]][a], [lo[1], hi[1]][b], [lo[2], hi[2]][c]]) for a in (0, 1) for b in (0, 1)
         for c in (0, 1)]
    idx = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]]
    return [[v[q] for q in f] for f in idx]


def clip(faces, n, d):
    """the convex polyhedron (its faces) cut to n . x <= d, the cut face added"""
    out, cap = [], []
    for f in faces:
        poly = []
        m = len(f)
        for q in range(m):
            P, Q = f[q], f[(q + 1) % m]
            sp, sq = n @ P - d, n @ Q - d
            if sp <= 0:
                poly.append(P)
            if (sp < 0 < sq) or (sq < 0 < sp):
                X = P + (Q - P) * (sp / (sp - sq))
                poly.append(X)
                cap.append(X)
            elif sp == 0:
                cap.append(P)
        if len(poly) >= 3:
            out.append(poly)
    if len(cap) >= 3:
        C = sum(cap) / len(cap)
        e1 = cap[0] - C
        if np.linalg.norm(e1) == 0:
            e1 = cap[1] - C
        e1 = e1 / np.linalg.norm(e1)
        e2 = np.cross(n, e1)
        order = np.argsort([math.atan2((q - C) @ e2, (q - C) @ e1) for q in cap])
        pts = []
        for q in order:
            if not pts or np.linalg.norm(cap[q] - pts[-1]) > 1e-15:
                pts.append(cap[q])
        if len(pts) >= 3:
            out.append(pts)
    return out


def poly_int(faces, t):
    """the integrals of rho and of 1 over a convex polyhedron: tetrahedra from its vertex mean, collapsed Gauss"""
    if not faces:
        return 0.0, 0.0
    allv = [q for f in faces for q in f]
    C = sum(allv) / len(allv)
    p, w = GL5
    p = 0.5 * (p + 1.0)
    w = 0.5 * w
    U, Vv, W = np.meshgrid(p, p, p, indexing='ij')
    WW = np.einsum('i,j,k->ijk', w, w, w)
    xi = np.array([U, Vv * (1 - U), W * (1 - U) * (1 - Vv)])
    jac = (1 - U) ** 2 * (1 - Vv)
    I = V = 0.0
    for f in faces:
        for q in range(1, len(f) - 1):
            M = np.array([f[0] - C, f[q] - C, f[q + 1] - C]).T
            det = abs(np.linalg.det(M))
            if det == 0.0:
                continue
            x = C + np.einsum('ij,jklm->klmi', M, xi)
            I += det * float(np.sum(WW * jac * rho_exact(x, t)))
            V += det * float(np.sum(WW * jac))
    return I, V


def main(pair, one, r):
    reg, geo, ep, tp = cc.errors(pair)
    _, geo1, e1, t1 = cc.errors(one)
    cvp, names = cc.read_tec(os.path.join(pair, 'OUTPUT', 'field.tec'))
    cv1, names1 = cc.read_tec(os.path.join(one, 'OUTPUT', 'field.tec'))
    rn, rn1 = cc.rho_name(names), cc.rho_name(names1)
    nodes = read_nodes(os.path.join(pair, 'INPUT', 'ic.tec'))
    nodes1 = read_nodes(os.path.join(one, 'INPUT', 'ic.tec'))
    L = open(os.path.join(pair, 'INPUT', 'cut.txt')).read().split('\n')
    i0 = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
    cls, grp, vol = {}, {}, {}
    for n in range(i0 + 1, i0 + 1 + int(L[i0].split()[1])):
        t = L[n].split()
        key = tuple(int(v) for v in t[:4])
        cls[key], grp[key], vol[key] = int(t[4]), int(t[5]), float(t[6])
    members = {}
    for k, g in grp.items():
        if g:
            members.setdefault(g, []).append(k)
    keys = list(ep)
    Ip, Vp = hex_int(cells_of(nodes, keys), tp)
    whole = {k: (Ip[q], Vp[q]) for q, k in enumerate(keys)}
    pl = owner_planes(r)
    opn = {}
    worst = 0.0
    for k in cls:
        if cls[k] != 1:
            continue
        b, i, j, kk = k
        faces = cube_faces(nodes[b][kk - 1, j - 1, i - 1], nodes[b][kk, j, i])
        for n, d in pl:
            faces = clip(faces, n, d)
            if not faces:
                break
        Ii, Vi = poly_int(faces, tp)
        Iw, Vw = whole[k] if k in whole else hex_int(cells_of(nodes, [k]), tp)
        opn[k] = (Iw - Ii, Vw - Vi)
        worst = max(worst, abs((Vw - Vi) - vol[k]) / Vw)
    print('  r = %d: open volumes of the %d cut cells clipped here against cut.txt: max |dV| / V = %.2e'
          % (r, len(opn), worst))

    def average(k):
        I = V = 0.0
        for m in (members[grp[k]] if grp.get(k, 0) else [k]):
            Ii, Vi = opn[m] if cls.get(m, 0) == 1 else whole[m]
            I += Ii
            V += Vi
        return I / V

    ea = {k: (abs(cvp[k][rn] - average(k)), geo[k]['vo']) for k in ep}
    keys1 = list(e1)
    I1, V1 = hex_int(cells_of(nodes1, keys1), t1)
    ea1 = {k: (abs(cv1[k][rn1] - I1[q] / V1[q]), geo1[k]['vo']) for q, k in enumerate(keys1)}
    insideH = [k for k in e1 if cc.inside_H(geo1[k]['x'], r)]
    for name, f in (('G regular', lambda q: q.startswith('G regular')), ('G band', lambda q: q.startswith('G band')),
                    ('G cut+grouped', lambda q: q.startswith('G cut') or q.startswith('G grouped')),
                    ('H', lambda q: q.startswith('H'))):
        ks = [k for k in ep if f(reg[k])]
        line = '  r = %d, %-13s' % (r, name)
        for lab, E, E1 in (('point', ep, e1), ('average', ea, ea1)):
            pe = cc.l1([E[k] for k in ks])
            ref = cc.l1([E1[k] for k in ks if k[0] == 1 and k in E1]) if name == 'G regular' else \
                cc.l1([E1[k] for k in insideH])
            line += '  %s L1 %.4e / %.4e = %.3f' % (lab, pe, ref, pe / ref)
        print(line)


if __name__ == '__main__':
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]))

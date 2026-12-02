#!/usr/bin/env python3
"""The measures and verdicts of the cut-overlap gates, from case folders of make_deck.py run by MOSE (regions.txt,
INPUT/ic.tec, INPUT/cut.txt, OUTPUT/diagnostic.tec or field.tec, run.log). Each mode prints its figures and a line
"[ok  ]" or "[FAIL]" per verdict; the exit status is 1 when a verdict fails.

usage: check_cut.py <mode> <case>... [options]
  freestream <case>...     one residual of a uniform state (rest or a uniform flow): per region, max over the cells of
                           |R_q| V_upd / (F_q h^2) of each conserved q, F_q the scale of q's flux in the state; for a
                           closed cell R = F . (sum of its outward area vectors) / V_upd, so this is the closure defect
                           of the cell in units of h^2. Bound 3.7e-12, every region. At rest also the step ratio below.
  contact <case>...        one residual of a linear density carried by a uniform flow at uniform pressure:
                           |d rho/dt + u . grad rho| / |u . grad rho| per region, over the cells two or more from the
                           outer faces of G (closer, a stencil holds a ghost cell of an outer face, whose linear
                           extrapolation of T and p is not linear in rho, or the face's flux of the cell). Exact
                           part (G regular, G band, H inner) bound 6e-11; band part (G cut, G grouped, H layers 1-2)
                           bound 0.25: the fills of the 105 ghosts are convex blends, first order where a donor is
                           dropped.
  contact106 <bound> <case>...   the contact of contact-x on B, whose cut block has 106 faces: per region over every
                           cell, the outer faces of the cut block included (the band next to its 106 face lies on
                           them), but only the regions of the cut: G band and H layer 2 at most 6e-11; G cut, G grouped
                           and H layer 1 at most <bound> (0.25 with the fills ATLAS writes; with the exact fills of
                           the state contact-x-exact, 6e-11). G regular and H inner are printed, not gated: next to the
                           faces x = 0 of the owner and x = 1 of the cut block, normal to the flow, the regular
                           scheme's one-sided stencils are not exact for a linear field.
  late <case>...           the boundary records whose ghost cells are filled after the retired cells (the summary line
                           of run.log, on a retired cell and beside one) against the count from INPUT/bc.txt and
                           INPUT/cut.txt by the rule of Mark_Late_Records: on a retired cell (not 102, 105, 106, 410);
                           beside one, the second cell along the face of 103, 104, 301, 302, 400, 503-506, the second
                           and third of the codes of the default branch (502 among them), the cell next to the opposite
                           k face of 200 on a 3-D mesh; 101 and 201 are not counted here (a deck with them stops).
  drift <tol> [-m <mtol>] <case>...   the run's totals of mass and energy (own open volumes, retired cells left out)
                           against INPUT/ic.tec: relative drift bound <tol>, the solution finite. With -m (a periodic
                           cube, whose total momentum is conserved) also each momentum component: the change of its
                           total over the sum of |rho u_i| V at the end, bound <mtol>.
  drift-vs <factor> <one block> <case>   as drift, the bound <factor> times the one block's own drift (the larger of
                           mass and energy), the one block finite too.
  finite <case>...         the solution finite.
  merge <tol> <case>...    one residual (a steady forward-Euler step) from a state whose two members of a group differ:
                           the state after the set-up is the field less the step's increment (diagnostic.tec holds
                           -R dt / V_upd), each group's members one state; per group, the change of the total over
                           its members' open volumes against INPUT/ic.tec of the mass and of every row beyond the
                           pressure (rho times the turbulence variable), over the sum of their magnitudes: bound
                           <tol> (the set-up's merge takes the volume-weighted mean of the conserved variables).
  rsum <tol> [-m <mtol>] <case>...   one residual in a closed box: |sum R V| / sum |R V| of mass and energy, bound
                           <tol>; with -m (a periodic cube) the same of each momentum component, bound <mtol>.
  viscous <exact> <band> [-e <exact> <fill> <fill regions>] <ns case> <euler case> [<ns case> <euler case>...]
                           one residual of the state linvel (a uniform viscous stress tau) with Navier-Stokes and with
                           the Euler equations: the viscous part of each cell's momentum residual, the difference of the
                           two, is tau . (sum of its outward area vectors), zero for a closed cell. Per region, max over
                           the cells two or more from the outer faces of G of |R_v| V_upd / (|tau| h^2) (|tau| the
                           Frobenius norm, mu of the case's transport table at the temperature of the state). Bound
                           <band> in H layer 1 (the faces between two of its cells take a tangential gradient from the
                           ghost cells of the 105 faces, convex blends, not exact for a linear field), <exact> in every
                           other region (the pieces and the open faces of the cut cells and groups among them). With -e
                           also the energy row: the work of the stress, whose rate per cell is div(tau . u) = tau : grad u
                           (tau uniform, u linear), exact when each face takes the velocity of its centroid; per region
                           the miss in units of |tau| |u| h^2 (u at the cell), bound <fill> in the regions of the list
                           <fill regions> (as in viscous-t, an item may carry its own bound), <exact> in every other.
  viscous-t <exact> <fill> <fill regions> <ns case> <euler case> [<ns case> <euler case>...]
                           one residual of the states lintemp and linvelt (make_deck.py: a linear temperature at
                           uniform density, at rest or with the velocity of linvel) with Navier-Stokes and with the
                           Euler equations, under make_deck.py's transport-linear table: viscosity mu and conductivity
                           k proportional to the temperature T, so linear in space with constant gradients. The
                           difference of the two residuals is the viscous part, of which a cell's closed form follows
                           from the divergence theorem: at rest the energy rate div(k grad T) = (dk/dT) |grad T|^2; with
                           the velocity the momentum rate div(mu S0) = (dmu/dT) S0 . grad T (S0 = grad u + grad u^T -
                           2/3 div u I, constant). Each face and piece carries mu or k at the temperature of its state,
                           and the flux of a linear field through a plane face is its value at the centroid times the
                           area: exact when the state of the face is taken at its centroid. Per region, max over the
                           cells two or more from the outer faces of G of the miss in units of the flux through a face
                           of area h^2 (k |grad T| h^2, mu |S0| h^2, at the cell's temperature). Bound <fill> in the
                           regions of the comma-separated list <fill regions> (H layer 1: the faces between two of its
                           cells take a tangential gradient from the ghost cells of the 105 faces, convex blends),
                           <exact> in every other region. An item of the list may carry its own bound, <region>=<bound>.
  turbulence <exact> <fill> <fill regions> <case>...   one residual of the state linnut (Spalart-Allmaras, rho nu~ linear, at rest,
                           uniform density and pressure, no wall: the wall distance 1e8) with Navier-Stokes. The
                           convective fluxes vanish (no mass flux at rest), so the rate of rho nu~ is the model's
                           diffusion as MOSE codes it, div((mu + rho nu~) grad nu~) / sigma through the faces and pieces
                           plus the cell source rho (cb2 / sigma |grad nu~|^2 + P - D) (the density-gradient term zero),
                           times the point-implicit factor of a steady step: for a linear nu~ with gradient g,
                           (1 + cb2) / sigma rho |g|^2 + rho (P - D), P and D (round-off at that distance) from the
                           coded formulas at the cell's nu~. Per region, max over the cells two or more from the outer
                           faces of G of |rate - exact| V_upd / (F h^2), F = (mu + rho nu~) |g| / sigma the flux through
                           a face of area h^2. The cell source takes the gradients of nu~ and of the density by central
                           differences, and in the least-squares cells of the cut (the cut block's cells next to the
                           cut, the owner's cells that hold pieces) from their least-squares gradients. Bound <fill> in
                           the regions of the comma-separated list <fill regions> (H layer 1: the 105 ghost cells in its
                           stencils, convex blends; G cut and G grouped: their pieces take the owner's state from slopes
                           through those ghost cells), <exact> in every other region. An item of the list may carry
                           its own bound, <region>=<bound>.
  stable <case>...         the shear shearv decaying in a run that writes its solution every few steps
                           (OUTPUT/field<n>.tec): per region and over the whole mesh (the retired cells left out),
                           the largest |u| at the start (INPUT/ic.tec) and at each solution in turn, which must never
                           grow (to 1e-12 relative), every solution finite.
  order <pair> <one block> <r> [<bound>]   the vortex tube in the periodic cube: rho at the position of each cell
                           against the exact vortex at the final time (run.log); L1 (weighted by the open volume) per
                           region of the pair and of the one block in the same cells of G (G regular) or in its cells
                           inside H (the other regions); with <bound>, the ratio pair / one block of every region at
                           most <bound>.

The step ratio (freestream, at rest): the smallest step of the groups and of the cut cells in no group, each against the
smallest step of the regular cells of the same block (G regular and G band), at least 0.25. Why 0.25: at rest every face
carries the sound speed c, so a cell's step is cfl 2 V / (c times the area of its faces and pieces). A regular cube of
side h has 2 h^3 / (6 h^2). A cut cell in no group keeps at least half its volume (below one half it is grouped); its
faces keep at most their whole area, 6 h^2, and each plane of the owner's boundary that crosses it adds at most
sqrt(3) h^2 of pieces (the largest section of a cube is sqrt(2) h^2: a loose bound); so its step is at least
0.5 x 6 / (6 + n sqrt(3)) of the regular one with n planes: 0.39 for one (a face of the owner), 0.32 for two (an
edge), 0.268 for three (a corner). The bound is below the corner's. A group is not bounded so: its volume is at least
about one half of a cell (the partner's), under at most ten faces plus the pieces, 3 / (10 + 2 sqrt(3)) = 0.22, while the
pieces of a member shrink with its volume; its figure is measured, smallest 0.81 (A20 at level 2), and held to the same
0.25. The smallest step sets the step of a time-accurate run: the bound keeps the cut from dividing it by more than
four. Printed with the minimum are the area of the pieces of the cell that sets it and the number of faces of the owner
they lie on.
Standard library only.
"""
import math
import os
import sys

RU, W, CP = 8314.46261815324, 28.970418, 1004.5     # test/common/Air (constant cp)
RG = RU / W
GAMMA = CP / (CP - RG)
EXACT = {'contact': -(60.0 * 1.1 + 30.0 * (-0.7) + 15.0 * 0.5), 'contact-x': -(60.0 * 1.1)}
fails = 0


def region_bounds(fill, items):
    """the bound of each region of a list of fill regions: <region>=<bound>, or <fill> for an item without one"""
    out = {}
    for item in items:
        name, _, b = item.partition('=')
        out[name.strip()] = float(b) if b else fill
    return out


def verdict(ok, text):
    global fails
    print('  [%s] %s' % ('ok  ' if ok else 'FAIL', text))
    if not ok:
        fails += 1


def read_tec(path):
    with open(path) as f:
        lines = f.read().split('\n')
    names = lines[0].split('=', 1)[1].replace('"', ' ').split()
    zones, cur = [], None
    for l in lines[1:]:
        s = l.strip()
        if s.startswith('ZONE'):
            dims = {}
            for key in ('I', 'J', 'K'):
                dims[key] = int(s.split(' %s=' % key)[1].split(',')[0]) if (' %s=' % key) in s else \
                    int(s.split('%s=' % key)[1].split(',')[0])
            cur = [dims, []]
            zones.append(cur)
        elif s and cur is not None and (s[0].isdigit() or s[0] in '+-.' or s[:3].lower() in ('nan', 'inf')):
            cur[1].extend(s.split())
    out = {}
    for b, (d, toks) in enumerate(zones, 1):
        ni, nj, nk = d['I'], d['J'], d['K']
        nn, nc = ni * nj * nk, (ni - 1) * (nj - 1) * (nk - 1)
        vals = [float(v) for v in toks]
        pos = 3 * nn
        var = {}
        for nm in names[3:]:
            var[nm] = vals[pos:pos + nc]
            pos += nc
        for k in range(nk - 1):
            for j in range(nj - 1):
                for i in range(ni - 1):
                    n = i + (ni - 1) * (j + (nj - 1) * k)
                    out[(b, i + 1, j + 1, k + 1)] = {v: var[v][n] for v in var}
    return out, names[3:]


def regions(folder):
    reg, geo = {}, {}
    state = None
    with open(os.path.join(folder, 'regions.txt')) as f:
        for l in f:
            if l.startswith('#'):
                state = l.split('state')[1].split()[0]
                continue
            a, b = l.rstrip('\n').split('|')
            t = a.split()
            key = (int(t[0]), int(t[1]), int(t[2]), int(t[3]))
            reg[key] = ' '.join(t[4:])
            v = [float(x) for x in b.split()]
            geo[key] = {'vu': v[0], 'vo': v[1], 'h': v[2], 'x': v[3:6]}
    return reg, geo, state


def rho_name(names):
    for n in names:
        if n in ('rho', 'rho1', 'rho(1)'):
            return n
    return names[0]


def pieces(folder):
    """per cut cell its pieces (count, area, the faces of H they lie on), and the members of each group per member"""
    L = open(os.path.join(folder, 'INPUT', 'cut.txt')).read().split('\n')
    npc, gid = {}, {}
    i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
    for n in range(i + 1, i + 1 + int(L[i].split()[1])):
        t = L[n].split()
        if int(t[5]) > 0:
            gid.setdefault(int(t[5]), []).append(tuple(int(v) for v in t[:4]))
    i = next(n for n, l in enumerate(L) if l.startswith('PIECES'))
    for n in range(i + 1, i + 1 + int(L[i].split()[1])):
        t = L[n].split()
        g = tuple(int(v) for v in t[5:9])
        a = math.sqrt(sum(float(v) ** 2 for v in t[9:12]))
        c, s, f = npc.get(g, (0, 0.0, set()))
        npc[g] = (c + 1, s + a, f | {(int(t[0]), int(t[4]))})
    return npc, {c: m for m in gid.values() for c in m}


def one_residual(folder, contact):
    reg, geo, state = regions(folder)
    cv, names = read_tec(os.path.join(folder, 'OUTPUT', 'diagnostic.tec'))
    ic, _ = read_tec(os.path.join(folder, 'INPUT', 'ic.tec'))
    s0 = ic[(1, 1, 1, 1)]
    rho, u, p = s0['rho1'], [s0['u'], s0['v'], s0['w']], s0['p']
    c = math.sqrt(GAMMA * p / rho)
    um = math.sqrt(sum(x * x for x in u))
    E = p / (GAMMA - 1.0) + 0.5 * rho * um ** 2
    scale = {'mass': rho * (um + c), 'mom': p + rho * um ** 2, 'energy': (E + p) * (um + c)}
    cons = [n for n in names if n not in ('dt', 'beta')]
    rn = rho_name(cons)
    worst, dts = {}, {}
    for kk, val in cv.items():
        r = reg[kk]
        if r.startswith('G retired'):
            continue
        dt = val['dt']
        dts.setdefault(r.split(' (side')[0], []).append((dt, kk))
        for n in cons:
            rate = val[n] / dt
            if contact:
                if n != rn:
                    continue
                e = abs(rate - EXACT[state]) / abs(EXACT[state])
            else:
                q = 'mass' if n == rn else ('energy' if n.lower() in ('rhoe', 'rho_e', 'e') else 'mom')
                e = abs(rate) * geo[kk]['vu'] / (scale[q] * geo[kk]['h'] ** 2)
            key = (r, n)
            if key not in worst or e > worst[key][0]:
                worst[key] = (e, kk)
    return worst, dts, state, geo


def freestream(folders):
    for folder in folders:
        worst, dts, state, geo = one_residual(folder, False)
        name = os.path.basename(os.path.normpath(folder))
        w = max(worst.values())
        verdict(w[0] <= 3.7e-12, '%s, %s: max |R| V / (F h^2) = %.2e at %s (bound 3.7e-12)' % (name, state, w[0], w[1]))
        if state != 'uniform':
            continue
        regular = [v for r in dts if r in ('G regular', 'G band') for v in dts[r]]
        npc, grp = pieces(folder)
        for r in ('G grouped', 'G cut'):
            if r not in dts:
                continue
            dt, kk = min(dts[r])
            cells = grp.get(kk, [kk])
            area = sum(npc.get(c, (0, 0.0, set()))[1] for c in cells)
            faces = set().union(*[npc.get(c, (0, 0.0, set()))[2] for c in cells])
            ratio = dt / min(regular)[0]
            verdict(ratio >= 0.25, '%s: smallest step of %s / smallest regular step = %.4f at %s (pieces %.3f h^2 on %d '
                    'faces of H) (bound 0.25)' % (name, 'the groups' if r == 'G grouped' else 'the cut cells in no group',
                                                 ratio, kk, area / geo[kk]['h'] ** 2, len(faces)))


def contact(folders):
    for folder in folders:
        worst, _, state, _ = one_residual(folder, True)
        name = os.path.basename(os.path.normpath(folder))
        part = {'exact': [], 'band': []}
        for (r, _), (e, kk) in worst.items():
            if '(side 0)' in r or '(side 1)' in r:
                continue
            base = r.split(' (')[0]
            if base in ('G regular', 'G band', 'H inner'):
                part['exact'].append((e, kk, r))
            elif base in ('G cut', 'G grouped', 'H layer 1', 'H layer 2'):
                part['band'].append((e, kk, r))
        for p, bound in (('exact', 6e-11), ('band', 0.25)):
            e, kk, r = max(part[p])
            verdict(e <= bound, '%s: %s part max %.2e (%s, %s) (bound %g)' % (name, p, e, r, kk, bound))


def contact106(bound, folders):
    for folder in folders:
        worst, _, state, _ = one_residual(folder, True)
        name = os.path.basename(os.path.normpath(folder))
        part = {'exact': [], 'band': [], 'shown': []}
        for (r, _), (e, kk) in worst.items():
            base = r.split(' (')[0]
            if base in ('G band', 'H layer 2'):
                part['exact'].append((e, kk, r))
            elif base in ('G cut', 'G grouped', 'H layer 1'):
                part['band'].append((e, kk, r))
            else:
                part['shown'].append((e, kk, r))
        for p, b in (('exact', 6e-11), ('band', bound)):
            e, kk, r = max(part[p])
            verdict(e <= b, '%s: %s part max %.2e (%s, %s) (bound %g)' % (name, p, e, r, kk, b))
        for e, kk, r in sorted(part['shown'], key=lambda t: t[2]):
            print('         not gated: %-22s max %.2e at %s' % (r, e, kk))


def late(folders):
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        cls, dim = {}, {}
        for key in regions(folder)[0]:
            d = dim.setdefault(key[0], [0, 0, 0])
            dim[key[0]] = [max(d[q], key[q + 1]) for q in range(3)]
        L = open(os.path.join(folder, 'INPUT', 'cut.txt')).read().split('\n')
        i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
        for n in range(i + 1, i + 1 + int(L[i].split()[1])):
            t = L[n].split()
            cls[tuple(int(v) for v in t[:4])] = int(t[4])
        ndir = 3 if any(d[2] > 1 for d in dim.values()) else 2
        guide = {1: (1, 0, 0), 2: (-1, 0, 0), 3: (0, 1, 0), 4: (0, -1, 0), 5: (0, 0, 1), 6: (0, 0, -1)}

        def retired(b, c):
            return cls.get((b, c[0], c[1], c[2]), 0) == 2

        on = beside = 0
        for l in open(os.path.join(folder, 'INPUT', 'bc.txt')):
            t = l.split()
            if len(t) != 6 or not all(v.lstrip('-').isdigit() for v in t):
                continue
            b, c, f, code = int(t[0]), [int(t[1]), int(t[2]), int(t[3])], int(t[4]), int(t[5])
            if code in (101, 201):
                verdict(False, '%s: a connection record (%d): not counted by this check' % (name, code))
                return
            if code in (102, 105, 106, 410):
                continue
            g, n = guide[f], dim[b][(f - 1) // 2]
            if code in (103, 104, 301, 302, 400) or 503 <= code <= 506:
                read = [1] if n > 1 else []
            elif code in (0, 300, 420) or 401 <= code <= 407:
                read = []
            elif code == 200:
                read = []
                if ndir == 3 and retired(b, [c[0], c[1], dim[b][2] - c[2] + 1]):
                    read = None
            else:
                read = [q for q in (1, 2) if q < n]
            if retired(b, c):
                on += 1
            elif read is None or any(retired(b, [c[a] + q * g[a] for a in range(3)]) for q in read):
                beside += 1
        line = [l for l in open(os.path.join(folder, 'run.log'), errors='replace')
                if 'boundary records filled after the retired cells' in l]
        got = line[-1].split(':')[-1].split() if line else []
        ok = len(got) >= 7 and got[0] == str(on) and got[5] == str(beside)
        verdict(ok, '%s: records filled after the retired cells: MOSE "%s", the files %d on a retired cell, %d '
                'beside one' % (name, ' '.join(got) if got else 'no summary line', on, beside))


def totals(cv, reg, geo, rn):
    m = en = 0.0
    for kk, val in cv.items():
        if reg[kk].startswith('G retired'):
            continue
        rho = val[rn]
        u2 = val['u'] ** 2 + val['v'] ** 2 + val['w'] ** 2
        m += rho * geo[kk]['vo']
        en += (val['p'] / (GAMMA - 1.0) + 0.5 * rho * u2) * geo[kk]['vo']
    return m, en


def momentum(cv, reg, geo, rn):
    """the totals of rho u_i (open volumes, retired cells left out) and the sums of their magnitudes"""
    t, a = [0.0] * 3, [0.0] * 3
    for kk, val in cv.items():
        if reg[kk].startswith('G retired'):
            continue
        for i, q in enumerate(('u', 'v', 'w')):
            r = val[rn] * val[q] * geo[kk]['vo']
            t[i] += r
            a[i] += abs(r)
    return t, a


def finite_field(folder):
    fi, n1 = read_tec(os.path.join(folder, 'OUTPUT', 'field.tec'))
    return fi, n1, bool(fi) and all(math.isfinite(v) for val in fi.values() for v in val.values())


def drift(tol, folders, mtol=None):
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        reg, geo, _ = regions(folder)
        ic, n0 = read_tec(os.path.join(folder, 'INPUT', 'ic.tec'))
        fi, n1, fin = finite_field(folder)
        verdict(fin, '%s: the solution is finite' % name)
        if not fin:
            continue
        m0, e0 = totals(ic, reg, geo, rho_name(n0))
        m1, e1 = totals(fi, reg, geo, rho_name(n1))
        for q, a, b in (('mass', m0, m1), ('energy', e0, e1)):
            d = abs(b - a) / a
            verdict(d <= tol, '%s: relative drift of the total %s %.2e (bound %g)' % (name, q, d, tol))
        if mtol is not None:
            t0, _ = momentum(ic, reg, geo, rho_name(n0))
            t1, a1 = momentum(fi, reg, geo, rho_name(n1))
            for i, q in enumerate(('x', 'y', 'z')):
                d = abs(t1[i] - t0[i]) / a1[i] if a1[i] > 0.0 else 0.0
                verdict(a1[i] > 0.0 and d <= mtol, '%s: change of the total %s-momentum over sum |rho u_%s| V %.2e '
                        '(bound %g)' % (name, q, q, d, mtol))


def drift_of(folder):
    reg, geo, _ = regions(folder)
    ic, n0 = read_tec(os.path.join(folder, 'INPUT', 'ic.tec'))
    fi, n1, fin = finite_field(folder)
    if not fin:
        return None
    m0, e0 = totals(ic, reg, geo, rho_name(n0))
    m1, e1 = totals(fi, reg, geo, rho_name(n1))
    return max(abs(m1 - m0) / m0, abs(e1 - e0) / e0)


def drift_vs(factor, one, folder):
    d1 = drift_of(one)
    verdict(d1 is not None, '%s: the one block is finite, drift %s' % (
        os.path.basename(os.path.normpath(one)), '%.2e' % d1 if d1 is not None else '-'))
    if d1 is not None:
        drift(factor * d1, [folder])


def merge(tol, folders):
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        reg, geo, _ = regions(folder)
        ic, n0 = read_tec(os.path.join(folder, 'INPUT', 'ic.tec'))
        fi, n1, fin = finite_field(folder)
        dg, nd = read_tec(os.path.join(folder, 'OUTPUT', 'diagnostic.tec'))
        verdict(fin, '%s: the solution is finite' % name)
        if not fin:
            continue
        L = open(os.path.join(folder, 'INPUT', 'cut.txt')).read().split('\n')
        i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
        grp = {}
        for n in range(i + 1, i + 1 + int(L[i].split()[1])):
            t = L[n].split()
            if int(t[5]) != 0:
                grp.setdefault(int(t[5]), []).append(tuple(int(v) for v in t[:4]))
        r0, r1 = rho_name(n0), rho_name(n1)
        extra = [v for v in n0[n0.index('p') + 1:]]
        rows = [('mass', r0, r1, nd[0])] + [(v, v, v, v) for v in extra]
        for q, a0, a1, ad in rows:
            worst, at, moved = 0.0, None, 0
            for g, mem in grp.items():
                before = sum(ic[c][a0] * geo[c]['vo'] for c in mem)
                after = sum((fi[c][a1] - dg[c][ad]) * geo[c]['vo'] for c in mem)
                scale = sum(abs(ic[c][a0]) * geo[c]['vo'] for c in mem)
                moved += any(ic[c][a0] != ic[mem[0]][a0] for c in mem)
                e = abs(after - before) / scale if scale > 0.0 else 0.0
                if e >= worst:
                    worst, at = e, g
            verdict(worst <= tol, '%s: %s, the total over the members of each group before and after the set-up: '
                    'largest change %.2e at group %s, %d groups of %d with members that differ (bound %g)'
                    % (name, q, worst, at, moved, len(grp), tol))


def finite(folders):
    for folder in folders:
        verdict(finite_field(folder)[2], '%s: the solution is finite' % os.path.basename(os.path.normpath(folder)))


def rsum(tol, folders, mtol=None):
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        reg, geo, _ = regions(folder)
        cv, names = read_tec(os.path.join(folder, 'OUTPUT', 'diagnostic.tec'))
        rn = rho_name(names)
        rows = [(q, tol) for q in names if q == rn or q.lower() in ('rhoe', 'rho_e', 'e')]
        if mtol is not None:
            rows += [(q, mtol) for q in ('rhou', 'rhov', 'rhow')]
        for n, tol in rows:
            s = a = 0.0
            for kk, val in cv.items():
                if reg[kk].startswith('G retired') or val['dt'] == 0.0:
                    continue
                r = val[n] / val['dt'] * geo[kk]['vo']
                s += r
                a += abs(r)
            d = abs(s) / a if a > 0 else 0.0
            verdict(d <= tol, '%s: |sum R V| / sum |R V| of %s = %.2e (bound %g)' % (name, n, d, tol))


def stable(folders):
    import glob
    import re
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        reg, geo, _ = regions(folder)
        files = sorted(glob.glob(os.path.join(folder, 'OUTPUT', 'field[0-9]*.tec')),
                       key=lambda f: int(re.findall(r'field(\d+)\.tec$', f)[0]))
        seq = {}
        for path in [os.path.join(folder, 'INPUT', 'ic.tec')] + files:
            cv, _ = read_tec(path)
            if not cv or not all(math.isfinite(v) for val in cv.values() for v in val.values()):
                verdict(False, '%s: %s is not finite' % (name, os.path.basename(path)))
                break
            top = {}
            for kk, val in cv.items():
                r = reg[kk].split(' (side')[0]
                if r.startswith('G retired'):
                    continue
                u = math.sqrt(val['u'] ** 2 + val['v'] ** 2 + val['w'] ** 2)
                for key in (r, 'mesh'):
                    top[key] = max(top.get(key, 0.0), u)
            for key, v in top.items():
                seq.setdefault(key, []).append(v)
        verdict(len(files) >= 2, '%s: %d solutions written during the run' % (name, len(files)))
        for key in sorted(seq):
            s = seq[key]
            grow = max((b / a for a, b in zip(s, s[1:]) if a > 0.0), default=0.0)
            verdict(grow <= 1.0 + 1e-12, '%s: %s max |u| %s (largest ratio of consecutive %.4f)'
                    % (name, key, ' '.join('%.2e' % v for v in s), grow))


def mu_of(folder, T):
    """the viscosity of the transport table of a case at T, linear between its rows"""
    rows = []
    with open(os.path.join(folder, 'INPUT', 'transport.dat')) as f:
        for l in f:
            t = l.split()
            if len(t) == 3:
                try:
                    rows.append((float(t[0]), float(t[1])))
                except ValueError:
                    pass
    for (t0, m0), (t1, m1) in zip(rows, rows[1:]):
        if t0 <= T <= t1:
            return m0 + (m1 - m0) * (T - t0) / (t1 - t0)
    raise SystemExit('the temperature %g is outside the transport table of %s' % (T, folder))


def viscous(exact, band, pairs, ebounds=None):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    A = make_deck.LINVEL_GRAD
    for ns, eu in pairs:
        name = os.path.basename(os.path.normpath(ns))
        reg, geo, _ = regions(ns)
        cn, names = read_tec(os.path.join(ns, 'OUTPUT', 'diagnostic.tec'))
        ce, _ = read_tec(os.path.join(eu, 'OUTPUT', 'diagnostic.tec'))
        ic, n0 = read_tec(os.path.join(ns, 'INPUT', 'ic.tec'))
        s0 = ic[(1, 1, 1, 1)]
        mu = mu_of(ns, s0['p'] / (s0[rho_name(n0)] * RG))
        div = A[0][0] + A[1][1] + A[2][2]
        tau = [[mu * (A[i][j] + A[j][i]) - (2.0 / 3.0 * mu * div if i == j else 0.0) for j in range(3)] for i in range(3)]
        tn = math.sqrt(sum(tau[i][j] ** 2 for i in range(3) for j in range(3)))
        cons = [n for n in names if n not in ('dt', 'beta')]
        rn = rho_name(cons)
        en = [n for n in cons if n.lower() in ('rhoe', 'rho_e', 'e')]
        mom = [n for n in cons if n != rn and n not in en]
        work = sum(tau[i][j] * A[i][j] for i in range(3) for j in range(3))    # tau : grad u, W/m3
        part = {'exact': [], 'band': []}
        eworst = {}
        for kk, vn in cn.items():
            r = reg[kk]
            if r.startswith('G retired') or '(side 0)' in r or '(side 1)' in r:
                continue
            ve = ce[kk]
            e = max(abs(vn[n] / vn['dt'] - ve[n] / ve['dt']) for n in mom) * geo[kk]['vu'] / (tn * geo[kk]['h'] ** 2)
            p = 'band' if r == 'H layer 1' else 'exact'
            part[p].append((e, kk, r))
            if ebounds is not None:
                x = geo[kk]['x']
                u = [make_deck.LINVEL_U0[i] + sum(A[i][j] * x[j] for j in range(3)) for i in range(3)]
                un = math.sqrt(sum(v * v for v in u))
                rate = vn[en[0]] / vn['dt'] - ve[en[0]] / ve['dt']
                e = abs(rate - work) * geo[kk]['vu'] / (tn * un * geo[kk]['h'] ** 2)
                key = r.split(' (side')[0]
                if key not in eworst or e > eworst[key][0]:
                    eworst[key] = (e, kk)
        for p, bound in (('exact', exact), ('band', band)):
            e, kk, r = max(part[p])
            verdict(e <= bound, '%s: %s part max |R_v| V / (|tau| h^2) = %.2e (%s, %s) (bound %g)'
                    % (name, p, e, r, kk, bound))
        if ebounds is not None:
            print('  %s: the work of the stress, tau : grad u = %.6e W/m3' % (name, work))
            for key in sorted(eworst):
                e, kk = eworst[key]
                bound = ebounds[1].get(key, ebounds[0])
                verdict(e <= bound, '%s: energy, %s max |R_v - tau : grad u| V / (|tau| |u| h^2) = %.2e at %s (bound %g)'
                        % (name, key, e, kk, bound))


def viscous_t(exact, fill, fill_regions, pairs):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    A, g, T0 = make_deck.LINVEL_GRAD, make_deck.LINT_G, make_deck.LINT_T0
    mu_t, k_t = make_deck.LINT_MU0 / T0, make_deck.LINT_K0 / T0
    gn = math.sqrt(sum(v * v for v in g))
    div = A[0][0] + A[1][1] + A[2][2]
    S0 = [[A[i][j] + A[j][i] - (2.0 / 3.0 * div if i == j else 0.0) for j in range(3)] for i in range(3)]
    s0n = math.sqrt(sum(S0[i][j] ** 2 for i in range(3) for j in range(3)))
    for ns, eu in pairs:
        name = os.path.basename(os.path.normpath(ns))
        reg, geo, st = regions(ns)
        if st not in ('lintemp', 'linvelt'):
            verdict(False, '%s: state %s, lintemp or linvelt expected' % (name, st))
            continue
        cn, names = read_tec(os.path.join(ns, 'OUTPUT', 'diagnostic.tec'))
        ce, _ = read_tec(os.path.join(eu, 'OUTPUT', 'diagnostic.tec'))
        cons = [n for n in names if n not in ('dt', 'beta')]
        rn = rho_name(cons)
        en = [n for n in cons if n.lower() in ('rhoe', 'rho_e', 'e')]
        mom = [n for n in cons if n != rn and n not in en]
        if len(en) != 1 or len(mom) != 3:
            verdict(False, '%s: energy and three momentum components not found in %s' % (name, cons))
            continue
        worst = {}
        for kk, vn in cn.items():
            r = reg[kk]
            if r.startswith('G retired') or '(side 0)' in r or '(side 1)' in r:
                continue
            ve, x, h = ce[kk], geo[kk]['x'], geo[kk]['h']
            T = T0 + sum(g[d] * x[d] for d in range(3))
            if st == 'lintemp':
                rate = vn[en[0]] / vn['dt'] - ve[en[0]] / ve['dt']
                e = abs(rate - k_t * gn * gn) * geo[kk]['vu'] / (k_t * T * gn * h * h)
            else:
                e = max(abs(vn[mom[i]] / vn['dt'] - ve[mom[i]] / ve['dt'] - mu_t * sum(S0[i][j] * g[j] for j in range(3)))
                        for i in range(3)) * geo[kk]['vu'] / (mu_t * T * s0n * h * h)
            key = r.split(' (side')[0]
            if key not in worst or e > worst[key][0]:
                worst[key] = (e, kk)
        print('  %s: %s, the rate %s' % (name, st, 'of energy, (dk/dT) |grad T|^2 = %.6e W/m3' % (k_t * gn * gn)
              if st == 'lintemp' else 'of momentum, (dmu/dT) S0 . grad T = (%s) N/m3'
              % ', '.join('%.6e' % (mu_t * sum(S0[i][j] * g[j] for j in range(3))) for i in range(3))))
        for key in sorted(worst):
            e, kk = worst[key]
            bound = fill_regions.get(key, exact)
            verdict(e <= bound, '%s: %s max |R_v - exact| V / (F h^2) = %.2e at %s (bound %g)'
                    % (name, key, e, kk, bound))


SA_CB1, SA_CB2, SA_SIGMA, SA_K = 0.1355, 0.622, 2.0 / 3.0, 0.41      # MOSE_Lib_Spalart
SA_CW2, SA_CW3, SA_CV1 = 0.3, 2.0, 7.1
SA_CW1 = SA_CB1 / SA_K ** 2 + (1.0 + SA_CB2) / SA_SIGMA
NO_WALL = 1.0e8                                                     # the wall distance of a mesh without walls


def sa_source(rho, mu, nut, d):
    """production minus destruction of Spalart-Allmaras at rest (no vorticity), as SA_Source_Blk codes them, and the
    destruction's coefficient of the point-implicit factor"""
    chi = rho * nut / mu
    fv1 = chi ** 3 / (chi ** 3 + SA_CV1 ** 3)
    fv2 = 1.0 - chi / (1.0 + chi * fv1)
    sbar = nut / (SA_K ** 2 * d ** 2) * fv2
    st = sbar if sbar >= 0.0 else 0.0
    if st == 0.0:
        st = 1e-40
    r = min(nut / (st * SA_K ** 2 * d ** 2), 10.0)
    g = r + SA_CW2 * (r ** 6 - r)
    fw = g * ((1.0 + SA_CW3 ** 6) / (g ** 6 + SA_CW3 ** 6)) ** (1.0 / 6.0)
    return SA_CB1 * st * nut - SA_CW1 * fw * (nut / d) ** 2, 2.0 * SA_CW1 * fw * nut / d ** 2


def turbulence(exact, fill, fill_regions, folders):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    g = make_deck.LINNUT_G
    g2 = sum(v * v for v in g)
    gn = math.sqrt(g2)
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        reg, geo, _ = regions(folder)
        cv, names = read_tec(os.path.join(folder, 'OUTPUT', 'diagnostic.tec'))
        ic, n0 = read_tec(os.path.join(folder, 'INPUT', 'ic.tec'))
        s0 = ic[(1, 1, 1, 1)]
        rho = s0[rho_name(n0)]
        mu = mu_of(folder, s0['p'] / (rho * RG))
        cons = [n for n in names if n not in ('dt', 'beta')]
        if len(cons) != 6:
            verdict(False, '%s: diagnostic.tec holds %d conserved variables, 6 expected' % (name, len(cons)))
            continue
        nt = cons[5]
        worst, src = {}, 0.0
        for kk, val in cv.items():
            r = reg[kk]
            if r.startswith('G retired') or '(side 0)' in r or '(side 1)' in r:
                continue
            x = geo[kk]['x']
            nut = make_deck.LINNUT_A + sum(g[d] * x[d] for d in range(3))
            pd, cfi = sa_source(rho, mu, nut, NO_WALL)
            src = max(src, abs(pd) / ((1.0 + SA_CB2) / SA_SIGMA * g2))
            ex = ((1.0 + SA_CB2) / SA_SIGMA * rho * g2 + rho * pd) / (1.0 + val['dt'] * cfi)
            e = abs(val[nt] / val['dt'] - ex) * geo[kk]['vu'] / ((mu + rho * nut) * gn / SA_SIGMA * geo[kk]['h'] ** 2)
            key = r.split(' (side')[0]
            if key not in worst or e > worst[key][0]:
                worst[key] = (e, kk)
        print('  %s: |P - D| / ((1 + cb2) / sigma |g|^2) at most %.1e (no wall)' % (name, src))
        for key in sorted(worst):
            e, kk = worst[key]
            bound = fill_regions.get(key, exact)
            verdict(e <= bound, '%s: %s max |rate - exact| V / (F h^2) = %.2e at %s (bound %g)'
                    % (name, key, e, kk, bound))


# ---------------------------------------------------------------- the vortex tube (make_deck.py's vortexo state)
def vortex_rho(x, t):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    return make_deck.vortex(x, t, 0.5, 0.5, True)[0]


def final_time(folder):
    t = None
    for l in open(os.path.join(folder, 'run.log')):
        if 'Iter =' in l and 'Time =' in l:
            t = float(l.split('Time =')[1].split('|')[0])
    return t


def errors(folder):
    reg, geo, _ = regions(folder)
    cv, names = read_tec(os.path.join(folder, 'OUTPUT', 'field.tec'))
    rn = rho_name(names)
    t = final_time(folder)
    return reg, geo, {k: (abs(v[rn] - vortex_rho(geo[k]['x'], t)), geo[k]['vo']) for k, v in cv.items()
                      if not reg[k].startswith('G retired')}, t


def inside_H(x, r):
    """x inside the rotated box H of A20 at level r"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck as md
    h = 1.0 / (12 * r)
    c = [0.5137, 0.4871, 0.5063]
    nH = [max(2, md.rnd(L / (0.8 * h))) for L in (0.5, 0.4, 0.4)]
    L = [nH[a] * 0.8 * h for a in range(3)]
    R = md.rotation(*[a * (md.PI / 180.0) for a in (20.0, 15.0, 10.0)])
    d = [x[a] - c[a] for a in range(3)]
    loc = [sum(R[b][a] * d[b] for b in range(3)) for a in range(3)]
    return all(abs(loc[a]) <= L[a] / 2.0 for a in range(3))


def l1(items):
    v = sum(w for _, w in items)
    return sum(e * w for e, w in items) / v if v > 0 else float('nan')


def order(pair, one, r, bound):
    reg, geo, ep, tp = errors(pair)
    _, geo1, e1, t1 = errors(one)
    print('  r = %d: final times %.10e (pair), %.10e (one block)' % (r, tp, t1))
    oneH = l1([e1[k] for k in e1 if inside_H(geo1[k]['x'], r)])
    for name, f in (('G regular', lambda q: q.startswith('G regular')), ('G band', lambda q: q.startswith('G band')),
                    ('G cut+grouped', lambda q: q.startswith('G cut') or q.startswith('G grouped')),
                    ('H', lambda q: q.startswith('H'))):
        keys = [k for k in ep if f(reg[k])]
        pe = l1([ep[k] for k in keys])
        ref = l1([e1[k] for k in keys if k[0] == 1 and k in e1]) if name == 'G regular' else oneH
        text = 'r = %d, %-13s L1 %.4e, one block %.4e, ratio %.3f' % (r, name, pe, ref, pe / ref)
        if bound is None:
            print('  ' + text)
        else:
            verdict(pe / ref <= bound, text + ' (bound %g)' % bound)


if __name__ == '__main__':
    a = sys.argv[1:]
    if not a:
        raise SystemExit(__doc__)
    mode = a[0]
    if mode == 'freestream':
        freestream(a[1:])
    elif mode == 'contact':
        contact(a[1:])
    elif mode == 'contact106':
        contact106(float(a[1]), a[2:])
    elif mode == 'late':
        late(a[1:])
    elif mode == 'drift':
        if a[2] == '-m':
            drift(float(a[1]), a[4:], float(a[3]))
        else:
            drift(float(a[1]), a[2:])
    elif mode == 'drift-vs':
        drift_vs(float(a[1]), a[2], a[3])
    elif mode == 'finite':
        finite(a[1:])
    elif mode == 'merge':
        merge(float(a[1]), a[2:])
    elif mode == 'rsum':
        if a[2] == '-m':
            rsum(float(a[1]), a[4:], float(a[3]))
        else:
            rsum(float(a[1]), a[2:])
    elif mode == 'viscous':
        if a[3] == '-e':
            viscous(float(a[1]), float(a[2]), list(zip(a[7::2], a[8::2])),
                    (float(a[4]), region_bounds(float(a[5]), a[6].split(','))))
        else:
            viscous(float(a[1]), float(a[2]), list(zip(a[3::2], a[4::2])))
    elif mode == 'viscous-t':
        viscous_t(float(a[1]), float(a[2]), region_bounds(float(a[2]), a[3].split(',')), list(zip(a[4::2], a[5::2])))
    elif mode == 'turbulence':
        turbulence(float(a[1]), float(a[2]), region_bounds(float(a[2]), a[3].split(',')), a[4:])
    elif mode == 'stable':
        stable(a[1:])
    elif mode == 'order':
        order(a[1], a[2], int(a[3]), float(a[4]) if len(a) > 4 else None)
    else:
        raise SystemExit(__doc__)
    sys.exit(1 if fails else 0)

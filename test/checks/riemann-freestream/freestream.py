#!/usr/bin/env python3
"""Cases and check of RiemannFreeStream (run.sh): a uniform state on a box whose outer faces are all extrapolation (400).

usage:
  freestream.py case <dir> <state> <riemann-solver>
      <dir>/INPUT/ic.tec, INPUT/bc.txt and input.ini: the unit cube of N^3 cells, every outer face 400, the gas of
      test/common/Air in a uniform state, one steady forward-Euler step (cfl 0.5), MUSCL van Leer, conservative
      variables, the solver given, riemann-options-Mco = 0.1 (the solvers with a cutoff Mach number need it above 0)
      states: rest (rho 1.2 kg/m3, p 1e5 Pa) and oblique (the same moving along (60, 40, 20) m/s, Mach 0.22: the flow
      crosses every face of the box)
  freestream.py check <dir> <name> <bound>
      the residual of every cell and conserved row, e = |r / dt| h / F, F the flux scale of its row: rho (|u| + a),
      p + rho |u|^2 or (E + p)(|u| + a) of the state (r / dt the rate of the conserved variable, h the side of the
      cells: e is the imbalance of the fluxes of the cell over the flux through one face). A uniform state is
      preserved when e stays at round-off; prints the largest e of the corner, edge, face and inner cells and passes
      when the largest is at most <bound>. Exit status 1 otherwise, or when the run wrote no diagnostic output
The 400 face takes the flux of the state of its cell, F(q1), without the Riemann solver, and every other face the
flux of the solver: in a uniform state the solver must give F(q) for the cells next to the box faces to keep it.
Standard library only.
"""
import math
import os
import sys

N = 6
RU, W, CP = 8314.46261815324, 28.970418, 1004.5     # test/common/Air (constant cp)
RG = RU / W
GAMMA = CP / (CP - RG)
STATES = {'rest': (1.2, 0.0, 0.0, 0.0, 1.0e5), 'oblique': (1.2, 60.0, 40.0, 20.0, 1.0e5)}


def write_case(d, st, solver):
    os.makedirs(os.path.join(d, 'INPUT'), exist_ok=True)
    os.makedirs(os.path.join(d, 'OUTPUT'), exist_ok=True)
    h = 1.0 / N
    s = STATES[st]
    with open(os.path.join(d, 'INPUT', 'ic.tec'), 'w') as f:
        f.write(' VARIABLES ="x" "y" "z"  "rho1" "u" "v" "w" "p"\n')
        f.write(f" ZONE  T = B1-IG, I={N + 1}, J={N + 1}, K={N + 1}, DATAPACKING=BLOCK, "
                "VARLOCATION=([1-3]=NODAL,[4-8]=CELLCENTERED), SOLUTIONTIME=0.0\n")
        for axis in range(3):
            for k in range(N + 1):
                for j in range(N + 1):
                    for i in range(N + 1):
                        f.write(f" {(h * i, h * j, h * k)[axis]:.17E}\n")
        for m in range(5):
            f.write(f" {s[m]:.17E}\n" * N ** 3)
    rows = []
    for face in range(1, 7):
        axis, high = (face - 1) // 2, (face - 1) % 2
        others = [x for x in range(3) if x != axis]
        for b in range(1, N + 1):
            for a in range(1, N + 1):
                c = [0, 0, 0]
                c[axis] = N if high else 1
                c[others[0]], c[others[1]] = a, b
                rows.append('%8d%8d%8d%8d%8d%8d\n' % (1, c[0], c[1], c[2], face, 400))
    with open(os.path.join(d, 'INPUT', 'bc.txt'), 'w') as f:
        f.write(''.join(rows))
    lines = ['[MOSE-Parameters]', 'iter-threshold = 1', 'newrun = true', '',
             '[MOSE-Physics]', 'equations = euler', '',
             '[MOSE-Numerics]', 'cfl = 0.5', 'time-accurate = false', 'time-scheme = euler',
             'integration-variables = cons', 'space-reconstruction = MUSCL', 'flux-limiter = vanleer',
             'riemann-solver = %s' % solver, 'riemann-options-Mco = 0.1', '',
             '[MOSE-IO]', 'sol-format = tecplot ascii', '']
    with open(os.path.join(d, 'input.ini'), 'w') as f:
        f.write('\n'.join(lines))


def read_tec(path):
    """cell values of a one-zone Tecplot ASCII file in BLOCK packing: {(i, j, k): {name: value}}, the names"""
    with open(path) as f:
        lines = f.read().split('\n')
    names = lines[0].split('=', 1)[1].replace('"', ' ').split()
    dims, toks = None, []
    for l in lines[1:]:
        s = l.strip()
        if s.startswith('ZONE'):
            dims = [int(s.split(' %s=' % key)[1].split(',')[0]) if (' %s=' % key) in s else
                    int(s.split('%s=' % key)[1].split(',')[0]) for key in ('I', 'J', 'K')]
        elif s and dims is not None and (s[0].isdigit() or s[0] in '+-.' or s[:3].lower() in ('nan', 'inf')):
            toks.extend(s.split())
    ni, nj, nk = dims
    nc = (ni - 1) * (nj - 1) * (nk - 1)
    vals = [float(v) for v in toks]
    pos = 3 * ni * nj * nk
    out = {}
    for nm in names[3:]:
        col = vals[pos:pos + nc]
        pos += nc
        for m, v in enumerate(col):
            i, j, k = m % (ni - 1), (m // (ni - 1)) % (nj - 1), m // ((ni - 1) * (nj - 1))
            out.setdefault((i + 1, j + 1, k + 1), {})[nm] = v
    return out, names[3:]


def check(d, name, bound):
    path = os.path.join(d, 'OUTPUT', 'diagnostic.tec')
    if not os.path.isfile(path):
        print('  [FAIL] %s: no OUTPUT/diagnostic.tec (see %s/run.log)' % (name, d))
        return False
    cells, names = read_tec(path)
    ic, _ = read_tec(os.path.join(d, 'INPUT', 'ic.tec'))
    s0 = ic[(1, 1, 1)]
    rho, p = s0['rho1'], s0['p']
    um = math.sqrt(s0['u'] ** 2 + s0['v'] ** 2 + s0['w'] ** 2)
    c = math.sqrt(GAMMA * p / rho)
    E = p / (GAMMA - 1.0) + 0.5 * rho * um ** 2
    scale = {'mass': rho * (um + c), 'mom': p + rho * um ** 2, 'energy': (E + p) * (um + c)}
    rows = [x for x in names if x not in ('dt', 'beta')]
    h = 1.0 / N
    worst = {}
    for kk, val in cells.items():
        cls = ('inner', 'face', 'edge', 'corner')[sum(1 for x in kk if x in (1, N))]
        for r in rows:
            q = 'mass' if r in ('rho', 'rho1') else ('energy' if r.lower() in ('rhoe', 'rho_e', 'e') else 'mom')
            e = abs(val[r] / val['dt']) * h / scale[q]
            if not e <= 1.0e300:
                e = float('inf')
            if cls not in worst or e > worst[cls][0]:
                worst[cls] = (e, kk, r)
    top = max(worst.values())
    ok = top[0] <= bound
    print('  [%s] %s: largest e %.2e (cell %s, row %s); corner %.1e, edge %.1e, face %.1e, inner %.1e (bound %g)' % (
        'ok  ' if ok else 'FAIL', name, top[0], top[1], top[2], worst['corner'][0], worst['edge'][0], worst['face'][0],
        worst['inner'][0], bound))
    return ok


if __name__ == '__main__':
    if sys.argv[1] == 'case':
        write_case(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1] == 'check':
        sys.exit(0 if check(sys.argv[2], sys.argv[3], float(sys.argv[4])) else 1)
    else:
        sys.exit(__doc__)

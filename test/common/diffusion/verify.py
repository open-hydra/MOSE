#!/usr/bin/env python3
"""Verify a diffusion case (test/1D/diff1 or diff2) against the converged solution of reference_lowmach.py.

    verify.py <test> <tol T [K]> <tol p [Pa]> <N1> <N2> ...

Runs in the folder of the case, on the runs of run.sh, OUTPUT/n<N>/OUTPUT/field.tec, each grid twice as fine as the one
before. Criteria:
  1. the reference is converged: 128 and 256 points differ by less than 1e-3 K, and its internal energy, which the
     solver does not impose, is that of the initial state within 1e-6;
  2. the RMS errors of T and of every mass fraction fall with an order of at least 1.75 between the two finest grids
     (the scheme is of second order);
  3. on the finest grid the RMS error of T is at most <tol T>;
  4. on the finest grid the mean pressure, which changes in the closed box, is that of the reference within <tol p>.
The run.sh of each case holds its tolerances; its README.md says what they detect.

Exit status: 0 = pass, 1 = fail.
"""
import re
import sys

import numpy as np

import reference_lowmach as ref

SPECIES = ['CH4', 'H2O', 'N2', 'O2']


def read_field(path):
    """MOSE snapshot (Tecplot ASCII): time, cell centres, T, Y (species, N), p."""
    with open(path) as fh:
        head, zone = fh.readline(), fh.readline()
        I = int(re.search(r'I=\s*(\d+)', zone).group(1))
        t = float(re.search(r'SOLUTIONTIME=\s*([-+.0-9Ee]+)', zone).group(1))
        names = head.split('=', 1)[1].replace('"', ' ').split()
        values = []
        for line in fh:
            if 'AUXDATA' in line.upper():
                continue
            values.extend(float(v) for v in line.split())
    N, var, at = I - 1, {}, 0
    for c, name in enumerate(names):
        n = 4 * I if c < 3 else N
        var[name] = np.array(values[at:at + n])
        at += n
    xn = var['x'][:I]
    rho = np.array([var['rho(%d)' % (k + 1)] for k in range(len(SPECIES))])
    return t, 0.5 * (xn[1:] + xn[:-1]), var['T'], rho / rho.sum(0), var['p']


def main():
    if len(sys.argv) < 6:
        sys.exit('usage: verify.py <test> <tol T> <tol p> <N1> <N2> ...')
    test, tol_T, tol_p = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    grids = [int(a) for a in sys.argv[4:]]
    if any(b != 2 * a for a, b in zip(grids, grids[1:])):
        sys.exit('verify.py: each grid must be twice as fine as the one before')
    failed = []

    def check(what, ok, detail):
        print('   [%s] %s: %s' % ('ok  ' if ok else 'FAIL', what, detail))
        if not ok:
            failed.append(what)

    err, dp = [], 0.0
    print('   %5s %10s %12s' % ('N', 'T [K]', 'mean p [Pa]') + ''.join('%12s' % ('Y ' + s) for s in SPECIES) + '   (RMS errors)')
    for N in grids:
        t, x, T, Y, p = read_field('OUTPUT/n%d/OUTPUT/field.tec' % N)
        start, r = ref.solve([0.0, t])
        dT, dY = T - ref.sample(r['T'], x), Y - ref.sample(r['Y'], x)
        dp = p.mean() - r['p']
        err.append([np.sqrt((dT**2).mean())] + list(np.sqrt((dY**2).mean(1))))
        print('   %5d %10.4f %12.3f' % (N, err[-1][0], dp) + ''.join('%12.3e' % e for e in err[-1][1:]))

    fine = ref.solve([t], N=256)[0]
    d = abs(fine['T'][::2] - r['T']).max()
    check('reference, 128 and 256 points', d < 1e-3, '%.1e K (tol 1e-3)' % d)
    d = abs(r['e'] / start['e'] - 1)
    check('reference, internal energy', d < 1e-6, '%.1e (tol 1e-6)' % d)
    order = np.log2(np.array(err[-2]) / np.array(err[-1]))
    for name, o in zip(['T'] + ['Y ' + s for s in SPECIES], order):
        check('order of ' + name, o >= 1.75, '%.2f (min 1.75)' % o)
    check('RMS error of T, N = %d' % grids[-1], err[-1][0] <= tol_T, '%.3f K (tol %g)' % (err[-1][0], tol_T))
    check('mean pressure, N = %d' % grids[-1], abs(dp) <= tol_p, '%.3f Pa (tol %g)' % (dp, tol_p))

    print(test + ': ' + ('FAILED' if failed else 'PASSED'))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())

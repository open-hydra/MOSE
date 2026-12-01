#!/usr/bin/env python3
"""Write one grid of a diffusion case (test/1D/diff1 or diff2). Runs in the folder of the case.

    build_case.py <folder> <N> <t_end [s]> <spacing of the outputs [s]>

writes <folder>/input.ini and <folder>/INPUT (ic.tec, bc.txt, links to the gas tables of INPUT/) for N cells in x.
The physics and the numerics are those of input.ini; only the final time and the spacing of the outputs change.
"""
import os
import re
import sys

import numpy as np

import reference_lowmach as ref

HERE = os.getcwd()      # the case


def main():
    folder, N, t_end, dt_out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    inp = os.path.join(folder, 'INPUT')
    os.makedirs(inp, exist_ok=True)
    os.makedirs(os.path.join(folder, 'OUTPUT'), exist_ok=True)
    for name in ('phase.txt', 'thermo.dat', 'transport.dat', 'diffusion.dat'):
        if not os.path.exists(os.path.join(HERE, 'INPUT', name)):      # diffusion.dat: only with schmidt = 0
            continue
        link = os.path.join(inp, name)
        if os.path.lexists(link):
            os.remove(link)
        os.symlink(os.path.join(HERE, 'INPUT', name), link)

    deck = open(os.path.join(HERE, 'input.ini')).read()
    for key, value in (('time-threshold', t_end), ('sol-dtime', dt_out)):
        deck, n = re.subn(r'(?m)^%s\s*=.*$' % key, '%s = %s' % (key, value), deck)
        if n != 1:
            sys.exit('build_case.py: no key %s in input.ini' % key)
    with open(os.path.join(folder, 'input.ini'), 'w') as fh:
        fh.write(deck)

    xn = np.linspace(0.0, ref.L, N + 1)
    partial, _, _ = ref.initial(0.5 * (xn[1:] + xn[:-1]), ref.Gas())
    I = N + 1
    with open(os.path.join(inp, 'ic.tec'), 'w') as fh:
        fh.write(' VARIABLES ="x" "y" "z" "rho1" "rho2" "rho3" "rho4" "u" "v" "w" "p"\n')
        fh.write(' ZONE  T = Block1, I=%d, J=2, K=2, DATAPACKING=BLOCK, '
                 'VARLOCATION=([1-3]=NODAL,[4-11]=CELLCENTERED), SOLUTIONTIME=0.0\n' % I)
        y, z = np.repeat([0.0, 1e-2], I), np.repeat([-5e-3, 5e-3], 2 * I)
        zero = np.zeros(N)
        for var in (np.tile(xn, 4), np.tile(y, 2), z, *partial, zero, zero, zero, zero + ref.P0):
            fh.writelines(' %.15E\n' % v for v in var)

    rows = ['%8d%8d%8d%8d%8d%8d' % (1, 1, 1, 1, 1, 201), '%8d' * 9 % (1, N, 1, 1, 2, 1, 0, 0, 1),
            '%8d%8d%8d%8d%8d%8d' % (1, N, 1, 1, 2, 201), '%8d' * 9 % (1, 1, 1, 1, 1, 1, 0, 0, 1)]
    for face, code in ((3, 300), (4, 300), (5, 0), (6, 0)):
        rows += ['%8d' * 6 % (1, i, 1, 1, face, code) for i in range(1, N + 1)]
    with open(os.path.join(inp, 'bc.txt'), 'w') as fh:
        fh.write('\n'.join(rows) + '\n')


if __name__ == '__main__':
    main()

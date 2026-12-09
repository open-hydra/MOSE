"""The Sod tube with a uniform tangential velocity, against the Sod tube without it (RiemannTangential).

  python3 -B tangential_sod.py case V        INPUT/ic.tec (a file, not a link) from ../../1D/Sod79/INPUT/ic_x1.tec with
                                             v = V in every cell, a velocity along y, tangential to the faces between
                                             the cells of the tube; the nodes of every row along x take the x of the
                                             first row (those of the file differ by 1e-12 of the cell width from row to
                                             row), so that the faces between the cells are normal to x and the others
                                             normal to y or z, to the last bit
  python3 -B tangential_sod.py compare A B V the field B of the run with v = V against the field A of the run without
                                             it: density, u and pressure within TOL of their largest values in A, v - V
                                             and w within TOL of V (exit status 0 when they are)

A uniform velocity added to the whole field moves the solution of the Euler equations with it and changes nothing else.
Along y, on a tube one cell thick in y and in z, it changes neither the normal velocities of the faces between the
cells, on which a Riemann solver iterates, nor the time step, which takes the x direction alone in a 1-D case; the gas
it carries through the y faces of a cell leaves through the opposite face: the two runs agree to round-off. On the
nodes of the file, whose faces are tilted by 1e-12, they differ by 3e-10.
"""
import os
import re
import sys

SOD = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '1D', 'Sod79', 'INPUT', 'ic_x1.tec')
TOL = 1.0e-12          # about 100 times the largest difference measured, 1.0e-14 (pressure, exact solver)


def read(path):
    """Variable names, the first two lines, and the values of each variable, of a one-zone ASCII Tecplot file with
    BLOCK packing (nodal coordinates, cell-centred variables)."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    names = [a or b for a, b in re.findall(r'"([^"]*)"|([^\s,"]+)', lines[0].split('=', 1)[1])]   # quoted or not
    zone = lines[1]
    ni, nj, nk = (int(re.search(k + r'\s*=\s*(\d+)', zone).group(1)) for k in ('I', 'J', 'K'))
    vals = ' '.join(lines[2:]).split()
    nn, nc = ni * nj * nk, (ni - 1) * max(nj - 1, 1) * max(nk - 1, 1)
    out, pos = {}, 0
    for q, name in enumerate(names):
        cnt = nn if q < 3 else nc
        out[name] = [float(v) for v in vals[pos:pos + cnt]]
        pos += cnt
    return names, lines[:2], out


def case(speed):
    names, head, val = read(SOD)
    x = val[names[0]]
    ni = len(x) // 4                              # nodes of a row along x (two rows in y, two in z)
    val[names[0]] = x[:ni] * 4
    val['v'] = [speed] * len(val['v'])
    os.makedirs('INPUT', exist_ok=True)
    if os.path.lexists('INPUT/ic.tec'):
        os.remove('INPUT/ic.tec')                 # a link to the Sod tube: never write through it
    with open('INPUT/ic.tec', 'w') as out:
        out.write('\n'.join(head) + '\n')
        for name in names:
            out.write(''.join(f' {v:.15E}\n' for v in val[name]))


def compare(a_path, b_path, speed):
    names, _, a = read(a_path)
    _, _, b = read(b_path)
    ok = True
    rows = [(name, a[name], b[name], max(abs(v) for v in a[name])) for name in (names[3], 'u', 'p')]   # names[3]: rho
    rows += [('v - V', [speed] * len(b['v']), b['v'], speed), ('w', [0.0] * len(b['w']), b['w'], speed)]
    for name, va, vb, scale in rows:
        err = max(abs(x - y) for x, y in zip(va, vb)) / scale
        good = err <= TOL
        ok = ok and good
        print(f'    {name:6s} {err:.3e} of the {"largest" if name in (names[3], "u", "p") else "speed V"}  '
              f'[{"ok  " if good else "FAIL"}]')
    return ok


if __name__ == '__main__':
    if sys.argv[1] == 'case':
        case(float(sys.argv[2]))
    elif sys.argv[1] == 'compare':
        sys.exit(0 if compare(sys.argv[2], sys.argv[3], float(sys.argv[4])) else 1)
    else:
        sys.exit('unknown request ' + sys.argv[1])

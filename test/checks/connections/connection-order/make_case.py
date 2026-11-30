"""Inputs of the ConnectionOrder tests.

A 2-D square, x and y in [0, 1] m, one cell thick in z, as two blocks of 16 x 8 square cells cut at y = 0.5:
  block 1, y in [0, 0.5]: i along x, j along y (the cut is its face 4, j = 8);
  block 2, y in [0.5, 1]: i along -y, j along x (the cut is its face 2, i = 8), so the index directions of the two blocks
           are permuted across the cut, as in meshes where blocks meet with different orientations.
The connection records (101) of the cut pair face 4 of block 1 with face 2 of block 2: two faces of the same parity, so
neither cell is on the low-index side of the face for both blocks, and the solver must still pick the record that computes
the flux of the face without looking at the order of the records in bc.txt. All other faces have the null type (0): no
flux, so no cell sums two boundary contributions whose order follows bc.txt.

Two more cases have block 1 thinner across the cut, y in [0.5 - n H, 0.5] with n cells along j: the ghost cells of a
connection face are the first two cells of the block across it, so the second one repeats the only cell of block 1, and
the run warns.
  thin:   n = 1;
  thinmg: n = 2 with two multigrid levels: block 1 has one cell along j at level 2, whose records are INPUT/bc2.txt.

Two cases have three blocks, the middle one a single cell thick between two connections (layer-sorted, layer-reversed):
  block 1, y in [0, 0.5]: i along x, j along y (16 x 8);
  block 2, y in [0.5, 0.5 + H]: i along -y, j along x (1 x 16), permuted like block 2 above;
  block 3, y in [0.5 + H, 1]: i along x, j along y (16 x 7).
The second ghost cell of block 1 must not be the ghost cell that block 2 has on its other side: the record of that side
fills it in the same loop, so it would depend on the order of the records and on the threads, and between ranks it would
be that of the previous stage.

Gas: air of test/common/Air-viscous. State: at rest, rho = 1 kg/m3 and p = 1e5 Pa below the cut, rho = 0.125 kg/m3 and
p = 1e4 (1 + 0.5 sin(pi x)) Pa above it: a shock leaves the cut at once, varying along x, so the shock sensor switches at
the cells on both sides of the cut and its value there differs from side to side.

Usage (from the test directory):
  python3 -B make_case.py case sorted|reversed      INPUT/ic.tec and INPUT/bc.txt, with the bc.txt records sorted by block
                                                   and face, or the same records in reverse order
  python3 -B make_case.py case thin|thinmg          INPUT/ic.tec and INPUT/bc.txt of the thin cases (and INPUT/bc2.txt)
  python3 -B make_case.py case layer-sorted|layer-reversed   the three blocks, records sorted or in reverse order
"""
import os
import sys

NI, NJ = 16, 8                    # cells of block 1 along x and y; block 2 has NJ along -y and NI along x
H = 1.0 / NI                      # cell size, m
RGAS = 8314.46261815324 / 28.970418        # gas constant of FLINT for air, J/(kg K)
BC_NULL, BC_CONNECT = 0, 101
FMT = '{: .17E}'                  # 17 significant digits: exact round trip
SIN = __import__('math').sin
PI = __import__('math').pi
THIN = {'thin': 1, 'thinmg': 2}   # cells of block 1 along j in the thin cases
CUTS = {(1, 4): (2, 2), (2, 2): (1, 4)}   # (block, face) of the cut -> (block, face) across
LAYER = ('layer-sorted', 'layer-reversed')
LAYER_DIMS = {1: (NI, NJ), 2: (1, NI), 3: (NI, NJ - 1)}
# (block, face) of the two cuts of the layer cases -> (block, face) across; the cells along a cut have the same index
LAYER_CUTS = {(1, 4): (2, 2), (2, 2): (1, 4), (2, 1): (3, 3), (3, 3): (2, 1)}


def state(x, y):
    """rho, u, v, w, p at (x, y)."""
    if y < 0.5:
        return 1.0, 0.0, 0.0, 0.0, 1.0e5
    return 0.125, 0.0, 0.0, 0.0, 1.0e4 * (1.0 + 0.5 * SIN(PI * x))


def node(b, i, j, nj1):
    """(x, y) of node (i, j) of block b; block 1 has nj1 cells along j, below y = 0.5."""
    if b == 1:
        return i * H, 0.5 - (nj1 - j) * H
    return j * H, 1.0 - i * H


def layer_node(b, i, j, nj1):
    """(x, y) of node (i, j) of block b of the layer cases."""
    if b == 1:
        return i * H, j * H
    if b == 2:
        return j * H, 0.5 + (1 - i) * H
    return i * H, 0.5 + (1 + j) * H


def write_ic(path, nj1, dims=None, node=node):
    dims = dims or {1: (NI, nj1), 2: (NJ, NI)}
    with open(path, 'w') as f:
        f.write('VARIABLES = "x" "y" "z" "rho1" "u" "v" "w" "p"\n')
        for b in dims:
            ni, nj = dims[b]
            f.write(f'ZONE T="Block{b}", I={ni + 1}, J={nj + 1}, K=2, '
                    'DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-8]=CELLCENTERED)\n')
            for axis in range(3):
                for k in range(2):
                    for j in range(nj + 1):
                        for i in range(ni + 1):
                            x, y = node(b, i, j, nj1)
                            f.write(' ' + FMT.format((x, y, k * H)[axis]) + '\n')
            cells = []
            for j in range(nj):
                for i in range(ni):
                    xs = [node(b, i + a, j + c, nj1) for a in (0, 1) for c in (0, 1)]
                    cells.append(state(sum(p[0] for p in xs) / 4.0, sum(p[1] for p in xs) / 4.0))
            for var in range(5):
                f.write(''.join(' ' + FMT.format(c[var]) + '\n' for c in cells))


def face_cell(dims, face, t):
    """(i, j) of cell t along a face 1-4 of a block of dims cells."""
    ni, nj = dims
    return {1: (1, t), 2: (ni, t), 3: (t, 1), 4: (t, nj)}[face]


def write_bc(path, reverse, dims, cuts):
    """Records of blocks of dims cells (a multigrid level has them halved), connected by cuts."""
    records = []                                   # (block, i, j, k, face, type, data)
    for b, (ni, nj) in dims.items():
        for face in range(1, 7):
            if face in (1, 2):
                cells = [((1 if face == 1 else ni), j) for j in range(1, nj + 1)]
            elif face in (3, 4):
                cells = [(i, (1 if face == 3 else nj)) for i in range(1, ni + 1)]
            else:
                cells = [(i, j) for j in range(1, nj + 1) for i in range(1, ni + 1)]
            for i, j in cells:
                if (b, face) in cuts:              # the cell across has the same index along the cut
                    bs, fs = cuts[b, face]
                    js = face_cell(dims[bs], fs, j if face in (1, 2) else i)
                    data = f'{bs:8d}{js[0]:8d}{js[1]:8d}{1:8d}{fs:8d}{1:8d}{0:8d}{0:8d}{1:8d}'
                    records.append((b, i, j, 1, face, BC_CONNECT, data))
                else:
                    records.append((b, i, j, 1, face, BC_NULL, None))
    if reverse:
        records.reverse()
    with open(path, 'w') as f:
        for (b, i, j, k, face, t, data) in records:
            f.write(f'{b:8d}{i:8d}{j:8d}{k:8d}{face:8d}{t:8d}\n')
            if data is not None:
                f.write(data + '\n')
    return len(records)


def main():
    cases = ('sorted', 'reversed') + tuple(THIN) + LAYER
    if len(sys.argv) != 3 or sys.argv[1] != 'case' or sys.argv[2] not in cases:
        sys.exit('usage: make_case.py case ' + '|'.join(cases))
    name = sys.argv[2]
    os.makedirs('INPUT', exist_ok=True)
    nj1 = THIN.get(name, NJ)
    if name in LAYER:
        write_ic(os.path.join('INPUT', 'ic.tec'), nj1, LAYER_DIMS, layer_node)
        n = write_bc(os.path.join('INPUT', 'bc.txt'), name == 'layer-reversed', LAYER_DIMS, LAYER_CUTS)
    else:
        write_ic(os.path.join('INPUT', 'ic.tec'), nj1)
        n = write_bc(os.path.join('INPUT', 'bc.txt'), name == 'reversed', {1: (NI, nj1), 2: (NJ, NI)}, CUTS)
    if os.path.lexists(os.path.join('INPUT', 'bc2.txt')):
        os.remove(os.path.join('INPUT', 'bc2.txt'))
    if name == 'thinmg':
        write_bc(os.path.join('INPUT', 'bc2.txt'), False, {1: (NI // 2, nj1 // 2), 2: (NJ // 2, NI // 2)}, CUTS)
    print(f'{3 if name in LAYER else 2} blocks with permuted indices across the cuts, {n} boundary records, {name}')


if __name__ == '__main__':
    main()

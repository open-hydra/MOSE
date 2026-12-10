"""InletDirection (run.sh), part 2: the subsonic inlets with the flow direction normal on faces whose normal has no x component.

With alpha and beta both normal the gas enters along the normal of the face. The angles are defined against x
(v = u tan alpha, w = u tan beta): a direction in the y-z plane has no such angles, and the face normal is taken as it
is.

A 1-D tube: NX cells of DX along its axis, one cell of DX across; slip walls (300) on the j faces, null (0) k faces, the
inlet at one end and an extrapolation face (400) at the other. Calorically perfect air of test/common/Air at p = 1e5 Pa
and T = 300 K, its gas moving in through the inlet face at W = 0.1 a along the normal. One forward Euler step with
first-order reconstruction and HLLC. The velocity of the inlet cell then keeps no component across the normal: the face
state, whose velocity is along the normal, adds none, and the walls and the interior face add none.

The tube is that along x turned by an orthogonal matrix Q (TUBES, by columns: the images of the directions of i, j, k):
  x   Q = I;
  r   the turn that takes x to (1, 1, 1)/sqrt(3): a normal with three components;
  yz  the turn that takes x to (0, cos 30, sin 30): a normal in the y-z plane, without an x component.
Each inlet type of TYPES on the faces 1 and 2 of each tube: the component of the velocity of the inlet cell across the
normal below 1e-9 of a. With the angles of the normal resolved through atan(n_y/n_x) and atan(n_z/n_x), both 90 degrees
when n_x = 0, the ratio of n_y to n_z was lost: the gas entered the tube yz along (0, 1, 1)/sqrt(2).

Usage (from the test directory):
  python3 -B inlet_normal.py list             the names of the cases
  python3 -B inlet_normal.py case NAME        INPUT/ic.tec and INPUT/bc.txt of case NAME
  python3 -B inlet_normal.py check            every case from OUTPUT/<case>.tec; exit status 0 when all pass
"""
import math
import os
import re
import sys

NX = 8
DX = 0.01
P, T = 1.0e5, 300.0
CP = 1004.5
RGAS = 8314.46261815324 / 28.970418
GAMMA = CP / (CP - RGAS)
RHO = P / (RGAS * T)
A = math.sqrt(GAMMA * RGAS * T)
W = 0.1 * A
TOL = 1.0e-9

R3, R2, R6 = math.sqrt(3.0), math.sqrt(2.0), math.sqrt(6.0)
C30, S30 = math.cos(math.pi / 6.0), math.sin(math.pi / 6.0)
TUBES = {
    "x": ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
    "r": ((1.0 / R3, 1.0 / R3, 1.0 / R3), (-1.0 / R2, 1.0 / R2, 0.0), (-1.0 / R6, -1.0 / R6, 2.0 / R6)),
    "yz": ((0.0, C30, S30), (1.0, 0.0, 0.0), (0.0, -S30, C30)),
}
# the record of each inlet type after its header line: the gas enters (401 and 407: p0 above the pressure of the gas
# of the cell at rest; 403 and 404: the mass flux of the gas of the cell; 408: its normal velocity)
P0 = 1.05 * P
TYPES = {
    401: f"{T:.15E}, {P0:.15E}, normal, normal, 1.0, 1.0,",
    403: f"{T:.15E}, {RHO * W:.15E}, normal, normal, 1.0, 1.0,",
    404: f"{T:.15E}, {RHO * W:.15E}, normal, normal, 1.0, 1.0,",
    407: f"{T:.15E}, {P0:.15E}, {P:.15E}, normal, normal, 1.0, 1.0,",
    408: f"{T:.15E}, {W:.15E}, normal, normal, 1.0, 1.0,",
}
CASES = {f"t{t}{tube}{face}": (t, tube, face) for t in TYPES for tube in TUBES for face in (1, 2)}


def inward(name):
    """Unit normal into the domain of the inlet face: the direction of i on face 1, the opposite one on face 2."""
    _, tube, face = CASES[name]
    s = 1.0 if face == 1 else -1.0
    return [s * c for c in TUBES[tube][0]]


def write_case(name):
    t, tube, face = CASES[name]
    q = TUBES[tube]
    vel = [W * c for c in inward(name)]
    for p in ("INPUT/ic.tec", "INPUT/bc.txt"):
        if os.path.lexists(p):
            os.remove(p)
    with open("INPUT/ic.tec", "w") as f:
        f.write(' VARIABLES ="x" "y" "z"  "rho1" "u" "v" "w" "p"\n')
        f.write(f" ZONE  T = B1-IG, I={NX + 1}, J=2, K=2, DATAPACKING=BLOCK, "
                "VARLOCATION=([1-3]=NODAL,[4-8]=CELLCENTERED), SOLUTIONTIME=0.0\n")
        for axis in range(3):
            for k in range(2):
                for j in range(2):
                    for i in range(NX + 1):
                        f.write(f" {q[0][axis] * (DX * i) + q[1][axis] * (DX * j) + q[2][axis] * (DX * k):.16E}\n")
        for value in (RHO, vel[0], vel[1], vel[2], P):
            f.write(f" {value:.16E}\n" * NX)
    with open("INPUT/bc.txt", "w") as f:
        for fc, i in ((1, 1), (2, NX)):
            if fc == face:
                f.write(f"       1     {i:3d}       1       1       {fc}     {t}\n")
                f.write(f"    {TYPES[t]}\n")
            else:
                f.write(f"       1     {i:3d}       1       1       {fc}     400\n")
        for fc, tt in ((3, 300), (4, 300), (5, 0), (6, 0)):
            for i in range(1, NX + 1):
                f.write(f"       1     {i:3d}       1       1       {fc}     {tt:3d}\n")


def read_field(path):
    """Cell values of a one-zone MOSE ASCII field (BLOCK packing), names quoted or not."""
    with open(path) as f:
        lines = f.read().splitlines()
    names = [a or b for a, b in re.findall(r'"([^"]*)"|([^\s,"]+)', lines[0].split('=', 1)[1])]
    values = [float(v) for v in " ".join(l for l in lines[2:] if not l.startswith("DATASETAUXDATA")).split()]
    nn, out, pos = (NX + 1) * 2 * 2, {}, 0
    for k, name in enumerate(names):
        cnt = nn if k < 3 else NX
        out[name] = values[pos:pos + cnt]
        pos += cnt
    return out, values


def check():
    fail = False
    for name, (t, tube, face) in CASES.items():
        head = f"{name} ({t}, tube {tube}, face {face})"
        path = os.path.join("OUTPUT", name + ".tec")
        if not os.path.isfile(path):
            print(f"    [FAIL] {head}: no field")
            fail = True
            continue
        field, values = read_field(path)
        if not all(math.isfinite(v) for v in values):
            print(f"    [FAIL] {head}: a value that is not finite")
            fail = True
            continue
        c = 0 if face == 1 else NX - 1
        vel = [field[v][c] for v in ("u", "v", "w")]
        n = inward(name)
        w = sum(a * b for a, b in zip(vel, n))
        across = math.sqrt(sum((v - w * x) ** 2 for v, x in zip(vel, n)))
        ok = across <= TOL * A and w > 0.0
        fail |= not ok
        print(f"    [{'ok  ' if ok else 'FAIL'}] {head}: velocity of the inlet cell along the normal into the domain "
              f"{w / A:.6f} a, across {across / A:.2e} a")
    sys.exit(1 if fail else 0)


def main():
    what = sys.argv[1]
    if what == "list":
        print(" ".join(CASES))
    elif what == "case":
        write_case(sys.argv[2])
    elif what == "check":
        check()
    else:
        sys.exit(f"unknown request {what}")


if __name__ == "__main__":
    main()

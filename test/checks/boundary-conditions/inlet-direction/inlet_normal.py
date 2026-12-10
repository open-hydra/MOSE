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
Each inlet type of TYPES on the faces 1 and 2 of the tubes x, r and yz: the component of the velocity of the inlet cell
across the normal below 1e-9 of a. With one angle normal (401 and 404, face 1; z the tube along z):
  x1d, r1d  normal, 0.2: the case with the azimuth of the normal as a number (0 and 45 degrees), within 1e-9 of a;
  r1e       0.3, normal: the case with the elevation of the normal written as w = u tan beta, within 1e-9 of a;
  z1b       0.3, normal on a normal along z: along the normal;
  z1n       normal, 0 on a normal along z, which has no azimuth: the direction (1, 0, 0) is parallel to the face, and the
            gas enters along the normal. With the angles of the normal resolved through atan(n_y/n_x) and atan(n_z/n_x), both 90 degrees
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
TUBES["z"] = ((0.0, 0.0, 1.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0))
# beta of the direction of r1e (0.3, normal: the elevation of (1, 1, 1)/sqrt(3)) written as w = u tan beta
BETA_R1E = repr(math.atan(math.tan(math.asin(1.0 / R3)) / math.cos(0.3)))
# name: (type, tube, face, alpha, beta, reference: "normal" for the gas entering along the normal, or the case with the
# angles as numbers)
CASES = {f"t{t}{tube}{face}": (t, tube, face, "normal", "normal", "normal")
         for t in TYPES for tube in ("x", "r", "yz") for face in (1, 2)}
for t in (401, 404):
    CASES.update({
        f"t{t}x1d": (t, "x", 1, "normal", "0.2", f"t{t}x1f"), f"t{t}x1f": (t, "x", 1, "0.0", "0.2", "-"),
        f"t{t}r1d": (t, "r", 1, "normal", "0.2", f"t{t}r1f"),
        f"t{t}r1f": (t, "r", 1, repr(math.pi / 4.0), "0.2", "-"),
        f"t{t}r1e": (t, "r", 1, "0.3", "normal", f"t{t}r1g"), f"t{t}r1g": (t, "r", 1, "0.3", BETA_R1E, "-"),
        f"t{t}z1b": (t, "z", 1, "0.3", "normal", "normal"),
        f"t{t}z1n": (t, "z", 1, "normal", "0.0", "normal"),
    })


def inward(name):
    """Unit normal into the domain of the inlet face: the direction of i on face 1, the opposite one on face 2."""
    tube, face = CASES[name][1], CASES[name][2]
    s = 1.0 if face == 1 else -1.0
    return [s * c for c in TUBES[tube][0]]


def write_case(name):
    t, tube, face, alpha, beta, _ = CASES[name]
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
                f.write(f"    {TYPES[t].replace('normal, normal', f'{alpha}, {beta}')}\n")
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


def inlet_velocity(name):
    """Velocity of the inlet cell from OUTPUT/<name>.tec; None when the file is missing or holds a value that is not
    finite."""
    path = os.path.join("OUTPUT", name + ".tec")
    if not os.path.isfile(path):
        return None
    field, values = read_field(path)
    if not all(math.isfinite(v) for v in values):
        return None
    c = 0 if CASES[name][2] == 1 else NX - 1
    return [field[v][c] for v in ("u", "v", "w")]


def check():
    fail = False
    res = {name: inlet_velocity(name) for name in CASES}
    for name, (t, tube, face, alpha, beta, against) in CASES.items():
        if against == "-":
            continue
        head = f"{name} ({t}, tube {tube}, face {face}, {alpha}, {beta})"
        vel = res[name]
        if vel is None or (against != "normal" and res[against] is None):
            print(f"    [FAIL] {head}: no field, or a value that is not finite")
            fail = True
            continue
        if against == "normal":
            n = inward(name)
            w = sum(a * b for a, b in zip(vel, n))
            across = math.sqrt(sum((v - w * x) ** 2 for v, x in zip(vel, n)))
            ok = across <= TOL * A and w > 0.0
            text = f"velocity along the normal into the domain {w / A:.6f} a, across {across / A:.2e} a"
        else:
            dv = max(abs(a - b) for a, b in zip(vel, res[against]))
            ok = dv <= TOL * A
            text = f"velocity of the inlet cell within {dv / A:.2e} a of {against}"
        fail |= not ok
        print(f"    [{'ok  ' if ok else 'FAIL'}] {head}: {text}")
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

"""BoundaryConditions.InletFaceVelocity (run.sh): inputs and judge of the gas velocity of the face state of an inflow
record, bc%u_face, which MOSE keeps for the couplers (hydra-MI2 hands it to IGLOO as the reference velocity of a 401/411
particle inlet).

The tube of checks/boundary-conditions/inlets: NX cells of DX along x, one cell of DX in y and in z, slip walls (300) on
the j faces, null (0) k faces, the record at one end and an extrapolation face (400) at the other. Calorically perfect air
of test/common/Air (cp = 1004.5 J/(kg K), molar mass 28.970418) at p = 1e5 Pa and T = 300 K, its gas moving along x at
the speed of the case. The driver (test/unit/inlet_face_velocity.f90) sets the case up and evaluates the residual once,
as hydra-MI2 does before a particle sweep that no gas iteration precedes, then writes bc%u_face of the record.

The face state, computed here apart from the solver (the inward normal is +x on face 1 and -x on face 2):
  404  T, g:     rho3 = p/(R T), the velocity g/rho3 along the inward normal; with angles alpha, beta [rad]
                 (face 1) the components along y and z are tan(alpha) and tan(beta) times the one along x
  403  T0, g:    the static temperature T3 of cp T3 + u^2/2 = cp T0, u = g R T3/p (the root of the quadratic), then
                 as 404 with T3
  408  T, un:    un along the inward normal (rel_fac = 1)
  502  mode 2:   applied as a 404 (srm_inflow) with the mass flux of the burn law at the pressure of the cell,
                 g = mdot_ref (p/p_ref)^n, and T3 of cp T3 + u^2/2 = cp T_af (MOSE: Newton to 1e-12 T_af)
  401  T0, p0:   the inflow root of the total enthalpy, total pressure and outgoing invariant (checks/.../inlets,
                 total_conditions.py), along the inward normal
  closed:        a 404 whose cell gas moves out, and a 401 whose reservoir cannot feed the face (p0 below p_stop):
                 slip walls, u_face = 0 exactly
Each component must agree within 1e-12 of the speed of sound (rounding of the formulas), the 502 case within 1e-10 a
(the Newton tolerance of SRM_Static_Temperature); the closed faces exactly 0.

Usage (from the test directory):
  python3 -B check.py case NAME        INPUT/ic.tec and INPUT/bc.txt of case NAME
  python3 -B check.py check NAME LOG   the u_face line of LOG against the face state of case NAME
"""
import math
import os
import sys

NX = 8
DX = 0.01
P, T = 1.0e5, 300.0
CP = 1004.5
RGAS = 8314.46261815324 / 28.970418           # universal gas constant of FLINT / molar mass of air
GAMMA = CP / (CP - RGAS)
G = 0.5 * (GAMMA - 1.0)
RHO = P / (RGAS * T)
A = math.sqrt(GAMMA * RGAS * T)
G_IN = 0.3 * RHO * A                 # mass flux of the 403, 404 and 502 records
UN_IN = 0.1 * A                      # velocity of the 408 record
ALPHA, BETA = 0.3, 0.2               # angles of the case 404a [rad]
T_AF = 1.5 * T                       # total temperature of the grain
N_BURN = 0.35                        # pressure exponent of the grain (p_ref = p: g = mdot_ref)
P0_401, P0_NOFEED = 2.0 * P, 0.2 * P

# name: (type, face, gas speed of the cell along +x / a, the record's line after the header)
CASES = {
    "404n1":    (404, 1, 0.1, f"{T:.15E}, {G_IN:.15E}, normal, normal, 1.0, 1.0,"),
    "404n2":    (404, 2, -0.1, f"{T:.15E}, {G_IN:.15E}, normal, normal, 1.0, 1.0,"),
    "404a1":    (404, 1, 0.1, f"{T:.15E}, {G_IN:.15E}, {ALPHA:.15E}, {BETA:.15E}, 1.0, 1.0,"),
    "403n1":    (403, 1, 0.1, f"{T:.15E}, {G_IN:.15E}, normal, normal, 1.0, 1.0,"),
    "408n1":    (408, 1, 0.1, f"{T:.15E}, {UN_IN:.15E}, normal, normal, 1.0, 1.0,"),
    "502m2n1":  (502, 1, -0.1, f"{G_IN:.15E}, {N_BURN:.15E}, {P:.15E}, {T_AF:.15E}, 2.0, 1.0,"),
    "401n1":    (401, 1, 0.0, f"{T:.15E}, {P0_401:.15E}, normal, normal, 1.0, 1.0,"),
    "404closed1": (404, 1, -0.1, f"{T:.15E}, {G_IN:.15E}, normal, normal, 1.0, 1.0,"),
    "401closed1": (401, 1, 0.1, f"{T:.15E}, {P0_NOFEED:.15E}, normal, normal, 1.0, 1.0,"),
}


def static_temperature(t0, g):
    """T3 of cp T3 + (g R T3 / p)^2 / 2 = cp t0."""
    a2 = (g * RGAS / P) ** 2
    return (-CP + math.sqrt(CP * CP + 2.0 * a2 * CP * t0)) / a2


def inflow_speed_401(p0, w_cell, t0):
    """Speed into the domain of the face state of a 401 inlet at (t0, p0), direction normal, cell (RHO, A, P) with
    velocity w_cell along the outward normal (total_conditions.py of checks/.../inlets); None when nothing enters."""
    a0 = math.sqrt(GAMMA * RGAS * t0)
    riem = A + G * w_cell
    c = (p0 / P) ** ((GAMMA - 1.0) / GAMMA) * (A / a0) ** 2
    d = G
    ya, yc = G * G + c * d, riem * riem - c * a0 * a0
    if riem > 0.0 and yc >= 0.0:
        return None
    w = (G * riem - math.sqrt((G * riem) ** 2 - ya * yc)) / ya
    a3 = math.sqrt(a0 * a0 - d * w * w)
    if w + a3 <= 0.0:
        a3 = a0 / math.sqrt(1.0 + d)
        w = -a3
    return -w


def expected(name):
    """(u, v, w) of the face state, and the tolerance in units of a."""
    btype, face, mach, _ = CASES[name]
    inward = 1.0 if face == 1 else -1.0
    if name.startswith("404closed") or name.startswith("401closed"):
        return (0.0, 0.0, 0.0), 0.0
    if btype == 404:
        un = G_IN / RHO
        if name == "404a1":
            return (un, un * math.tan(ALPHA), un * math.tan(BETA)), 1.0e-12
        return (inward * un, 0.0, 0.0), 1.0e-12
    if btype == 403:
        return (inward * G_IN * RGAS * static_temperature(T, G_IN) / P, 0.0, 0.0), 1.0e-12
    if btype == 408:
        return (inward * UN_IN, 0.0, 0.0), 1.0e-12
    if btype == 502:
        return (inward * G_IN * RGAS * static_temperature(T_AF, G_IN) / P, 0.0, 0.0), 1.0e-10
    if btype == 401:
        w_out = -inward * mach * A           # velocity along the outward normal
        return (inward * inflow_speed_401(P0_401, w_out, T), 0.0, 0.0), 1.0e-12
    sys.exit(f"no face state for {name}")


def write_case(name):
    btype, face, mach, line = CASES[name]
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
                        f.write(f" {(DX * i, DX * j, DX * k)[axis]:.15E}\n")
        for value in (RHO, mach * A, 0.0, 0.0, P):
            f.write(f" {value:.15E}\n" * NX)
    types = (btype, 400) if face == 1 else (400, btype)
    with open("INPUT/bc.txt", "w") as f:
        for fc, i, t in ((1, 1, types[0]), (2, NX, types[1])):
            f.write(f"       1     {i:3d}       1       1       {fc}     {t}\n")
            if t != 400:
                f.write(f"    {line}\n")
        for fc, t in ((3, 300), (4, 300), (5, 0), (6, 0)):
            for i in range(1, NX + 1):
                f.write(f"       1     {i:3d}       1       1       {fc}     {t:3d}\n")


def check(name, log):
    btype, face, _, _ = CASES[name]
    lines = [l.split() for l in open(log, errors="replace") if l.startswith(" u_face ")]
    if len(lines) != 1:
        print(f"    {len(lines)} u_face lines in {log} (expected 1)")
        sys.exit(1)
    rec, typ, fc, srm = int(lines[0][1]), int(lines[0][2]), int(lines[0][3]), lines[0][4]
    got = [float(x) for x in lines[0][5:8]]
    want, tol = expected(name)
    want_type, want_srm = (404, "T") if btype == 502 else (btype, "F")
    err = max(abs(g - w) for g, w in zip(got, want)) / A
    ok = typ == want_type and fc == face and srm == want_srm and err <= tol
    print(f"    record {rec} type {typ} face {fc} srm_inflow {srm}: u_face = ({got[0]:.12e}, {got[1]:.12e}, "
          f"{got[2]:.12e}) m/s, expected ({want[0]:.12e}, {want[1]:.12e}, {want[2]:.12e}); worst difference "
          f"{err:.2e} a (tolerance {tol:.0e} a){'' if ok else '  <-- differs'}")
    sys.exit(0 if ok else 1)


def main():
    what = sys.argv[1]
    if what == "case":
        write_case(sys.argv[2])
    elif what == "check":
        check(sys.argv[2], sys.argv[3])
    elif what == "names":
        print(" ".join(CASES))
    else:
        sys.exit(f"unknown request {what}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Cases of the cut-overlap gates on the meshes and files that ATLAS's BCB writes (this folder: README.md).

usage:
  make_deck.py case <deck> <r> <faces> <state> <case dir>
        the MOSE case: INPUT/ic.tec (the blocks of the deck, the state at the position each cell stands for), bc.txt and
        cut.txt (the files of <deck>-r<r>/: bc-<faces>.txt, cut.txt), inflow.dat (the table of the 410 face, read from
        the case folder) for the faces steady, and regions.txt:
        "block i j k region|V_upd V_own h x y z" of every cell (V_upd the volume its update divides by: of the group for
        a member of a group; V_own its own open volume; h the cube root of its volume (2-D: the side in the plane); x
        the position it stands for). Regions of the cut block: G regular, G band (a cut or grouped cell among its 26
        neighbours), G cut, G grouped, G retired, with "(side n)" for the cells n = 0, 1, 2 cells from its outer faces;
        of the owner: H layer 1, H layer 2 (the cells 1 and 2 from its 105 faces), H inner.
  make_deck.py atlas <deck> <r> <faces> <dir>
        the BCB deck (mesh.tec, input.ini, phase.txt, inflow.dat for steady) that wrote the files of <deck>-r<r>/
  make_deck.py periodic-k <case dir>
        B's periodic variant, in a case of the deck B: the k faces of its cut block (block 2) joined by 201 (face 5 of
        (i, j, 1) to face 6 of (i, j, nk)) on the columns where neither end is retired and the cut file lists neither k
        face (the set-up refuses a connection on a listed face), 400 elsewhere; INPUT/bc.txt rewritten
  make_deck.py extrapolation <case dir> lateral
        the symmetry planes (300) of INPUT/bc.txt on the faces 3 to 6 of the blocks (y and z) rewritten as extrapolated
        faces (400): C with extrapolated lateral faces, its ends x = 0, 4 symmetry planes
  make_deck.py kfaces <case dir> 300
        the faces across the thickness of a plane one cell thick (k faces, 0 as BCB writes them) rewritten as
        symmetry planes (300): CT as a planar case
  make_deck.py symmetry <case dir> <faces>
        the extrapolated faces (400) of INPUT/bc.txt on <faces> (all, or y0: the faces 3 of the blocks) rewritten as
        symmetry planes (300); W's are symmetry planes already
  make_deck.py walls <case dir> <code> <faces> [<value>]
        the slip walls (300) of INPUT/bc.txt on <faces> (all, or y0: the faces 3 of the blocks, y = 0 on B) rewritten
        as no-slip walls: 301 (its line q, ks, eps: q the heat flux into the gas, <value> W/m2, 0 without it; kG:
        -k WALLT_G, that of walltemp, k of the case's transport table at LINT_T0; T0: adiabatic) or 302 (T, 0, 0: the
        wall at <value> K; T0: at LINT_T0, the temperature of the rest state)
  make_deck.py fer14 <case dir>
        INPUT/phase.txt, thermo.dat, chemistry-info.txt, chemistry-Arrhenius.dat of test/1D/Fer14 linked (the links that
        cases.sh makes replaced), and INPUT/composition.txt of its species (elements H, O, AR), for the state react
  make_deck.py gas <case dir> <name>:<molar mass>...
        INPUT/phase.txt of these species and INPUT/thermo.dat holding the table of test/common/Air under each name
        (the links that cases.sh makes replaced)
  make_deck.py transport-linear <file>
        the transport table of the states lintemp and linvelt: viscosity and conductivity proportional to the temperature,
        LINT_MU0 and LINT_K0 at LINT_T0, rows of one kelvin from 1 to 10000 (MOSE interpolates linearly between them)
  make_deck.py transport-gas <table> <case dir>
        INPUT/transport.dat: the one zone of the transport table <table> under the name of each species of the case's
        INPUT/phase.txt (the link that cases.sh makes replaced): a viscous gas of make_deck.py gas
  make_deck.py transport-scaled <table> <file> <factor>
        the transport table <table> with its viscosity and conductivity times <factor> (the twin of a viscous run whose
        ghost cells and convective fluxes are those of the run, its viscous fluxes negligible)
decks (G the cut block, H the owner; r the level, 12 r cells of G per unit length):
  A20      G the unit cube, H a box of 0.5 x 0.4 x 0.4 of cells 0.8 h_G rotated by 20, 15 and 10 degrees about x, y, z
           around (0.5137, 0.4871, 0.5063)
  Aeq0     equal grids: H the box of N/2 x 0.4N x 0.4N cells of h_G from (0.25, 0.3, 0.3) (its x faces on node planes of
           G); H is block 1, so that the tie of sizes gives it the overlap
  A0e1e-6  H of cells about 0.8 h_G whose x-min face lies at the node plane x = 0.25 plus 1e-6 h_G (a layer of cut cells
           of open fraction 1e-6), its other faces at node planes plus h_G / 2
  D        wedge of 5 degrees, one cell thick: G x in [0, 1], r in [0.2, 0.7] (20 r x 10 r cells), H x in [0.3, 0.8],
           r in [0.35, 0.6]
  B        the box [0, 0.6] x [0, 1]^2 (block 1, the owner: its cells are the finer) and the block from
           x = 0.3 + 0.2 y + 0.1 z to 1 (block 2, the cut block); walls y, z = 0, 1 common to both; the cut block's
           sheared face lies inside the owner (its 106 faces)
  T        a plane one cell thick, t = 1e-3 h, 1e4 from the origin along x: G the unit square [1e4, 1e4 + 1] x [0, 1],
           H the box of 0.5 x 0.4 of A20 in the plane (cells 0.8 h) rotated by 20 degrees about z; ATLAS writes the
           faces across the thickness as 0 (zero gradient)
  W        G the unit cube, its face y = 0 a wall; H the box [0.3, 0.7] x [0.6 h, 0.55] x [0.3, 0.7] of cells about
           h / 4 (its two ghost layers below the face y = 0.6 h inside G): that face cuts the first layer of G parallel
           to the wall, open by 0.6
  C        a channel along x: G [0, 4] x [0, 1]^2 of 16 r x 4 r x 4 r cells, H [2, 4] x [0, 1]^2 of 16 r x 4 r x 4 r cells
           flush with G's end x = 4 (G's y and z node lines, cells half G's along x): the cut is H's face x = 2, on a
           node plane of G; 12 of the 16 columns of G's band (r = 1) lie on its outer faces y, z = 0, 1, four on two
  CT       C one cell thick, a plane: the blocks of C at level r in x and y, of thickness 1e-3 h_G along z; BCB
           writes the faces across the thickness as 0 (make_deck.py kfaces for 300)
  G1, D1   the cut block alone of A20 and of D (the one block of the references)
faces: the outer faces of G: extrapolation, symmetry (slip walls; C: of both blocks, make_deck.py extrapolation for its
  lateral faces extrapolated), periodic (A20, Aeq0, A0e1e-6, G1: the cube periodic
  in x, y and z), steady (B, G1: the shear inflow (410, inflow.dat) through x = 0, the back pressure (406) at x = 1,
  slip walls); B's walls and its faces x = 0, 1: symmetry or extrapolation (400)
states: uniform (rest), oblique (a uniform flow along (3, 2, 1)), pulse1d (C: a pulse of density and pressure at
  rest along x, 0.2 exp(-((x - 0.5) / 0.5)^2) of rho and 1.4 times that of p: an exactly one-dimensional flow), quadx
  (C: at rest, uniform density, p = P (1 + 0.2 ((x - 2) / 2)^2), quadratic in x about the cut), contact (rho = 1.3 + 1.1 x - 0.7 y + 0.5 z, uniform
  flow and pressure), contact-x (rho = 0.3 + 1.1 x, flow along x), bump (a bump of density and pressure at rest about the
  centre of the cube), bumpw (the same about (0.55, 0.45, 0), for the wedge), vortex (an isentropic vortex tube along z
  started at (0.2, 0.45)), vortexo (the same from (0.5, 0.5), in the periodic cube), vortexlm (vortexo with every
  velocity times VLM and the temperature dip times VLM^2: Mach about 1e-2), obliquelm (a uniform flow along (3, 2, 1)
  at Mach 1.1e-3), shear0 (the steady case's start),
  linvel (a linear velocity, LINVEL_U0 + LINVEL_GRAD x, at uniform density and pressure: a uniform viscous stress),
  linrad (the velocity (LINRAD_U0, LINRAD_A y, LINRAD_A z) at uniform density and pressure: a radial velocity
  proportional to the distance from the x axis, axisymmetric, so a wedge about x holds it; a uniform viscous stress),
  radx (linrad with the radial velocity r (LINRAD_A + RADX_E x), r the distance from the x axis: the hoop stress
  varies along x, the viscous force (2/3 mu RADX_E, 0, 0) is uniform), pois (the axial velocity POIS_U0 + POIS_B r^2
  at uniform density and pressure, Poiseuille's profile: the viscous force (4 mu POIS_B, 0, 0) uniform), axshear (the
  axial velocity AXS_U0 + AXS_B r: a uniform shear stress mu AXS_B across r, the viscous force (mu AXS_B / r, 0, 0)),
  linvelsym (LINVS_U0 + LINVS_GRAD x at uniform density and pressure: v proportional to y, u and w linear in x and z
  only, so that a symmetry plane y = 0 mirrors it exactly, with d v / d y and the derivatives along the plane non-zero),
  mms (the field periodic3d of the manufactured-solution driver, test/unit/mms.f90), linnut (at rest, uniform density
  and pressure, the turbulence variable of Spalart-Allmaras rho nu~ with nu~ = LINNUT_A + LINNUT_G . x, linear),
  lintemp (at rest, uniform density, the temperature LINT_T0 + LINT_G . x, linear, so the pressure too), linvelt (the
  velocity of linvel with the density and temperature of lintemp), shearv (at rest density and pressure, the shear
  u = SHEARV_A cos(2 pi y), v = w = 0: no gradient normal to the walls y = 0, 1, divergence free, decaying);
  a state name ending in +nut: that state with the column rhoNuTilde, rho NUT0 (1 + 20 f), f the fraction of the bump
  (bump, bumpw; uniform for the other states);
  contact-x-exact: contact-x with the fills of the owner's 105 faces exact for it, the donors and weights of each ghost
  layer replaced by two cells of G (not retired, not a group partner) whose positions bracket the ghost's along x, with
  the weights of linear interpolation in x (positive, sum 1: what the reader accepts); the ghost's position is that of
  the regular scheme along the index line, 2 x1 - x2 and 3 x1 - 2 x2 from the owner's cells 1 and 2;
  a state name ending in -own: the members of each group take the state at their own positions (their open
  centroids) instead of the group's, so that they differ (the set-up's merge of the group then acts);
  walltemp (at rest, uniform pressure, the temperature LINT_T0 + WALLT_G y, linear in y, the density p / (R T): no
  convective flux, the conduction of a wall y = 0 at LINT_T0); walltempp (the same temperature at the uniform density
  RHO, the pressure RHO R T: every variable of the fills linear, not at rest in the momentum); contact2 (two species, rho_s = a + b . x of CONTACT2, so
  their fractions vary in space, their sum the density of contact; its flow and pressure; the gas of make_deck.py
  gas); bump2 (bump's density and pressure at rest, two species, B of mass fraction BUMP2_Y[0] + BUMP2_Y[1] f, f the
  fraction of the bump, A the rest: a composition and a temperature that diffuse; the gas of make_deck.py gas);
  react (the gas of test/1D/Fer14, its mixture FER14_Y of H2, O2 and Ar, at rest at P, the temperature
  REACT_T[0] + REACT_T[1] f, f the
  fraction of the bump: 1800 K at the centre of the cube; make_deck.py fer14); wallvel (uniform density and pressure,
  the velocity (WALLV_G y, 0, 0) along a wall y = 0, zero on it: a uniform shear stress mu WALLV_G);
  tc (A20, at rest, rho 1.2, p 1e5: the turbulence variable of Spalart-Allmaras behind the plane normal to x one h_G
  before the centre of H's lower x face, oblique to every face of H, nu~ = TC_NUT, and beyond it TC_NUT exp(-s / (0.3
  h_G)), s the distance to the plane: a step with a steep foot);
  trace (A20, the nine species of test/common/CHO-N2-viscous: N2 and O2 of air at rho 1.2, H2 a trace of mass fraction
  TRACE_Y behind the plane of tc and TRACE_Y exp(-s / (0.3 h_G)) beyond it, the velocity of linvel, the pressure
  1e5 (1 + 0.02 (x + y + z)): a steep foot of one species in a flow whose velocity and pressure are not uniform);
  fronts of A20 across a plane one h_G before the centre of H's lower x face, normal to H's x axis (cn, sn, ss) or to x
  (co, so, rp: oblique to every face of H): cn, co a contact, rho 2.4 | 1.2, carried at 100 m/s along the normal at
  p = 1e5; sn, so a shock of Mach 1.5 and ss one of Mach 2.95 (p2 / p1 = 10) along the normal into rho 1.2, p 1e5 at
  rest; rp a Riemann problem at rest, rho 12 | 1.2, p 1e6 | 1e4
Standard library only.
"""
import math
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PI = 4.0 * math.atan(1.0)
RHO, P = 1.2, 1.0e5
LINVEL_U0 = (30.0, 15.0, 7.5)                                                          # m/s
LINVEL_GRAD = ((0.3, -0.2, 0.1), (0.05, 0.4, -0.3), (-0.1, 0.2, 0.25))                # du_i/dx_j, 1/s
LINRAD_U0, LINRAD_A = 20.0, 0.4                     # linrad: u = LINRAD_U0, (v, w) = LINRAD_A (y, z); m/s, 1/s
RADX_E = 0.4                                        # radx: (v, w) = (LINRAD_A + RADX_E x) (y, z); 1/(m s)
POIS_U0, POIS_B = 20.0, 20.0                        # pois: u = POIS_U0 + POIS_B (y^2 + z^2); m/s, 1/(m s)
AXS_U0, AXS_B = 20.0, 20.0                          # axshear: u = AXS_U0 + AXS_B (y^2 + z^2)^(1/2); m/s, 1/s
LINVS_U0 = (30.0, 0.0, 7.5)                                                            # m/s
LINVS_GRAD = ((0.3, 0.0, 0.1), (0.0, 0.4, 0.0), (-0.1, 0.0, 0.25))                     # du_i/dx_j, 1/s
LINNUT_A, LINNUT_G = 50.0, (20.0, -15.0, 10.0)                                       # nu~ (m2/s), its gradient (m/s)
RG = 8314.46261815324 / 28.970418                                                     # test/common/Air
LINT_T0, LINT_G = P / (RHO * RG), (40.0, -30.0, 20.0)                                 # K at the origin, K/m
LINT_MU0, LINT_K0 = 100.0, 13951.388889             # Pa s, W/(m K) at LINT_T0 (k: that of test/2D/viscous/mms)
SHEARV_A = 1.0                                                                        # m/s
NUT0 = 50.0                                                                          # m2/s
TC_NUT = 1.0e-3                                                                      # m2/s
TRACE_Y = 1.0e-4                                    # the state trace: the mass fraction of H2 behind its plane
TRACE_SPECIES = 9                                   # test/common/CHO-N2-viscous: CO CO2 H H2 H2O N2 O OH O2
WALLT_G = 40.0                                                                        # K/m, along y
WALLV_G = 60.0                                                                        # 1/s, du/dy of wallvel
CONTACT2 = ((0.6, (0.8, -0.2, 0.3)), (0.7, (0.3, -0.5, 0.2)))             # contact2: rho_s = a + b . x, kg/m3
FER14 = os.path.join(HERE, '..', '..', '..', '1D', 'Fer14', 'INPUT')     # the reacting gas H2-O2-Ar of test/1D/Fer14
FER14_Y = {'H2': 0.0127, 'O2': 0.1013, 'AR': 0.8861}                    # its mass fractions (test/1D/Fer14/input.ini)
REACT_T = (900.0, 4500.0)                                                # react: T = T0 + dT f, f the bump's fraction
BUMP2_Y = (0.2, 2.0)                                                     # bump2: Y_B = 0.2 + 2 f (f at most 0.2)
SPECIES = {'contact2': 2, 'react': 9, 'trace': TRACE_SPECIES, 'bump2': 2}   # states of more than one species
GAS = 'ideal-gas phase\nAir 28.959999\n'


# ---------------------------------------------------------------- geometry (the maps of the decks)
def rnd(x):
    if abs(x - math.trunc(x)) == 0.5:
        return 2 * int(math.floor(x / 2.0 + 0.5))
    return int(math.floor(x + 0.5))


def rotation(ax, ay, az):
    Rx = [[1.0, 0.0, 0.0], [0.0, math.cos(ax), -math.sin(ax)], [0.0, math.sin(ax), math.cos(ax)]]
    Ry = [[math.cos(ay), 0.0, math.sin(ay)], [0.0, 1.0, 0.0], [-math.sin(ay), 0.0, math.cos(ay)]]
    Rz = [[math.cos(az), -math.sin(az), 0.0], [math.sin(az), math.cos(az), 0.0], [0.0, 0.0, 1.0]]

    def mul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    return mul(Rz, mul(Ry, Rx))


def nodes(n, f):
    return [[[f(i / float(n[0]), j / float(n[1]), k / float(n[2])) for i in range(n[0] + 1)]
             for j in range(n[1] + 1)] for k in range(n[2] + 1)]


def box_block(n, o, L, angles=None, centre=None):
    """angles None: o + s L; else rotated about the centre (also for zero angles)"""
    c = centre if centre is not None else [o[a] + L[a] / 2.0 for a in range(3)]
    if angles is None:
        return nodes(n, lambda s, t, u: (o[0] + s * L[0], o[1] + t * L[1], o[2] + u * L[2]))
    R = rotation(*[a * (PI / 180.0) for a in angles])

    def f(s, t, u):
        b = [s * L[0], t * L[1], u * L[2]]
        b = [(b[a] + o[a]) - c[a] for a in range(3)]
        return tuple(R[a][0] * b[0] + R[a][1] * b[1] + R[a][2] * b[2] + c[a] for a in range(3))
    return nodes(n, f)


def wedge_block(n, x0, lx, r0, lr, dth):
    def f(s, t, u):
        r = r0 + t * lr
        th = (u - 0.5) * dth
        return (x0 + s * lx, r * math.cos(th), r * math.sin(th))
    return nodes(n, f)


def sheared_block(n, xl0, L, sh):
    def f(s, t, u):
        y = t * L[1]
        z = u * L[2]
        xl = xl0 + sh[0] * y + sh[1] * z
        return (xl + s * (xl0 + L[0] - xl), y, z)
    return nodes(n, f)


def geometry(name, r, faces):
    """(blocks, the BCB kinds of the faces {block: {face: kind}}, the extra sections of the BCB deck)"""
    N = 12 * r
    h = 1.0 / N
    ext = {f: faces for f in range(1, 7)}
    per = {}
    if faces == 'periodic':
        gb = 2 if name == 'Aeq0' else 1
        ext = {1: 'perx', 2: 'perx', 3: 'pery', 4: 'pery', 5: 'perz', 6: 'perz'}
        per = {'per' + a: {'type': 'periodic', 'faces': '%d %d' % (2 * q + 1, 2 * q + 2), 'blocks': '%d %d' % (gb, gb)}
               for q, a in enumerate('xyz')}
    if faces == 'steady':
        flow = {'inflow': {'type': 'inlet', 'time-file': 'inflow.dat'}, 'outflow': {'type': 'outlet', 'p': '100000.0'}}
        wall = {f: 'symmetry' for f in range(1, 7)}
        if name == 'G1':
            f1 = dict(wall)
            f1[1], f1[2] = 'inflow', 'outflow'
            return [box_block([N, N, N], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], (0.0, 0.0, 0.0))], {1: f1}, flow
        if name == 'B':
            blocks, kinds, _ = geometry('B', r, 'symmetry')
            kinds[1][1], kinds[2][2] = 'inflow', 'outflow'
            return blocks, kinds, flow
        raise SystemExit('faces steady: decks B and G1 only')
    cut = {f: 'chimera-cut' for f in range(1, 7)}
    G = box_block([N, N, N], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0])
    if name == 'G1':
        return [G], {1: ext}, per
    if name == 'D1':
        return [wedge_block([20 * r, 10 * r, 1], 0.0, 1.0, 0.2, 0.5, 5.0 * (PI / 180.0))], \
            {1: {f: faces for f in range(1, 5)}}, {}
    if name == 'A20':
        G = box_block([N, N, N], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], (0.0, 0.0, 0.0))
        c = [0.5137, 0.4871, 0.5063]
        hH = 0.8 * h
        nH = [max(2, rnd(L / hH)) for L in (0.5, 0.4, 0.4)]
        L = [nH[a] * hH for a in range(3)]
        H = box_block(nH, [c[a] - L[a] / 2.0 for a in range(3)], L, (20.0, 15.0, 10.0), c)
        return [G, H], {1: ext, 2: cut}, per
    if name == 'Aeq0':
        n = [N // 2, max(2, rnd(0.4 * N)), max(2, rnd(0.4 * N))]
        H = box_block(n, [0.25, 0.3, 0.3], [n[a] * h for a in range(3)])
        return [H, G], {1: cut, 2: ext}, per
    if name.startswith('A0e'):
        eps = float(name[3:])
        x0 = 0.25 + eps * h
        y0 = round(0.3 * N) * h + 0.5 * h
        Lx = 0.5 + (0.5 - eps) * h
        Ly = round(0.4 * N) * h
        n = [max(2, rnd(Lx / (0.8 * h))), max(2, rnd(Ly / (0.8 * h))), max(2, rnd(Ly / (0.8 * h)))]
        H = box_block(n, [x0, y0, y0], [Lx, Ly, Ly])
        return [G, H], {1: ext, 2: cut}, per
    if name == 'D':
        dth = 5.0 * (PI / 180.0)
        G = wedge_block([20 * r, 10 * r, 1], 0.0, 1.0, 0.2, 0.5, dth)
        H = wedge_block([rnd(12.5 * r), rnd(6.25 * r), 1], 0.3, 0.5, 0.35, 0.25, dth)
        return [G, H], {1: {f: faces for f in range(1, 5)}, 2: {f: 'chimera-cut' for f in range(1, 5)}}, {}
    if name == 'T':
        X0, t = 1.0e4, 1.0e-3 * h
        G = box_block([N, N, 1], [X0, 0.0, 0.0], [1.0, 1.0, t], (0.0, 0.0, 0.0))
        hH = 0.8 * h
        nH = [max(2, rnd(0.5 / hH)), max(2, rnd(0.4 / hH)), 1]
        L = [nH[0] * hH, nH[1] * hH, t]
        c = [X0 + 0.5137, 0.4871, 0.5 * t]
        H = box_block(nH, [c[a] - L[a] / 2.0 for a in range(3)], L, (0.0, 0.0, 20.0), c)
        f1 = {f: faces for f in range(1, 5)}
        f2 = {f: 'chimera-cut' for f in range(1, 5)}
        return [G, H], {1: f1, 2: f2}, {}
    if name == 'CT':
        t = 1.0e-3 * 0.25 / r
        G = box_block([16 * r, 4 * r, 1], [0.0, 0.0, 0.0], [4.0, 1.0, t])
        H = box_block([16 * r, 4 * r, 1], [2.0, 0.0, 0.0], [2.0, 1.0, t])
        f1 = {f: faces for f in range(1, 5)}
        f2 = dict(f1)
        f2[1] = 'chimera-cut'
        return [G, H], {1: f1, 2: f2}, {}
    if name == 'C':
        G = box_block([16 * r, 4 * r, 4 * r], [0.0, 0.0, 0.0], [4.0, 1.0, 1.0])
        H = box_block([16 * r, 4 * r, 4 * r], [2.0, 0.0, 0.0], [2.0, 1.0, 1.0])
        f2 = dict(ext)
        f2[1] = 'chimera-cut'
        return [G, H], {1: ext, 2: f2}, {}
    if name == 'W':
        G = box_block([N, N, N], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], (0.0, 0.0, 0.0))
        yc = 0.6 * h
        L = [0.4, 0.55 - yc, 0.4]
        H = box_block([max(2, rnd(L[a] / (0.25 * h))) for a in range(3)], [0.3, yc, 0.3], L)
        return [G, H], {1: {f: 'symmetry' for f in range(1, 7)}, 2: cut}, {}
    if name == 'B':
        G = box_block([rnd(0.6 * N), N, N], [0.0, 0.0, 0.0], [0.6, 1.0, 1.0], (0.0, 0.0, 0.0))
        H = sheared_block([rnd(0.7 * N * 0.8), rnd(N * 0.8), rnd(N * 0.8)], 0.3, [0.7, 1.0, 1.0], [0.2, 0.1])
        wall = {f: faces if faces == 'extrapolation' else 'symmetry' for f in range(1, 7)}
        f1, f2 = dict(wall), dict(wall)
        f1[2], f2[1] = 'chimera-cut', 'chimera-cut'
        return [G, H], {1: f1, 2: f2}, {}
    raise SystemExit('unknown deck ' + name)


def write_mesh(path, blocks, cellvars=None):
    """ASCII Tecplot BLOCK file of the nodes; cellvars: (names, [per block: [per variable: values]])"""
    names = ['x', 'y', 'z'] + (cellvars[0] if cellvars else [])
    with open(path, 'w') as f:
        f.write(' VARIABLES =' + ' '.join('"%s"' % v for v in names) + '\n')
        for b, nd in enumerate(blocks, 1):
            nk, nj, ni = len(nd), len(nd[0]), len(nd[0][0])
            loc = 'VARLOCATION=([1-3]=NODAL)' if not cellvars else \
                'VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED), SOLUTIONTIME=0.0' % len(names)
            f.write(' ZONE  T = Block%d, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, %s\n' % (b, ni, nj, nk, loc))
            for c in range(3):
                f.write(''.join(' %.17E\n' % nd[k][j][i][c] for k in range(nk) for j in range(nj) for i in range(ni)))
            if cellvars:
                for vals in cellvars[1][b - 1]:
                    f.write(''.join(' %.17E\n' % v for v in vals))


def atlas(name, r, faces, d):
    blocks, kinds, sections = geometry(name, r, faces)
    if os.path.isdir(d):
        shutil.rmtree(d)
    os.makedirs(d)
    write_mesh(os.path.join(d, 'mesh.tec'), blocks)
    with open(os.path.join(d, 'input.ini'), 'w') as f:
        f.write('[ATLAS-Parameters]\nBC-chimera = %s\n' % ('true' if len(blocks) > 1 else 'false'))
        if name in ('C', 'CT'):
            # H's face x = 4 a symmetry plane as declared, not connected to G's face there
            f.write('BC-force-connect = false\n')
        for b in range(1, len(blocks) + 1):
            f.write('\n[BCB-Block%d]\n' % b)
            for face, kind in sorted(kinds[b].items()):
                f.write('face%d = %s\n' % (face, kind))
        for sec, keys in sections.items():
            f.write('\n[%s]\n' % sec)
            for key, val in keys.items():
                f.write('%s = %s\n' % (key, val))
    with open(os.path.join(d, 'phase.txt'), 'w') as f:
        f.write(GAS)
    if faces == 'steady':
        write_inflow(os.path.join(d, 'inflow.dat'), blocks[0])
    print('%s r=%d: blocks %s' % (name, r, ' '.join('%dx%dx%d' % (len(n[0][0]) - 1, len(n[0]) - 1, len(n) - 1)
                                                   for n in blocks)))


def shear(y, z):
    """rho, u of the steady shear profile (units 1 kg/m3, sqrt(1e5) m/s)"""
    rho = 1.0 + 0.25 * math.sin(2 * PI * y) * math.exp(-((y - 0.5) / 0.3) ** 2) + 0.15 * (y - 0.5) ** 2 \
        + 0.1 * math.cos(PI * z) * (z - 0.5)
    u = 0.6 + 0.2 * math.cos(PI * y) + 0.1 * math.sin(3 * PI * y) + 0.1 * math.sin(PI * z) * (0.5 - z)
    return rho, u


def write_inflow(path, nd):
    """the state across face 1 of block 1 (nodes nd), as the 410 face reads it: two zones (times 0 and 1) of the face's
    nodes (I along j, J along k) and the shear profile at the centres of the face cells"""
    nk, nj = len(nd) - 1, len(nd[0]) - 1
    nodes_ = [nd[k][j][0] for k in range(nk + 1) for j in range(nj + 1)]
    cells = []
    for k in range(nk):
        for j in range(nj):
            c = [sum(nd[k + b][j + a][0][q] for a in (0, 1) for b in (0, 1)) / 4.0 for q in range(3)]
            rho, u = shear(c[1], c[2])
            cells.append([rho, u * US, 0.0, 0.0, 1.0e5])
    out = [' VARIABLES ="x" "y" "z" "rho(1)" "u" "v" "w" "p"\n']
    for it, t in enumerate((0.0, 1.0), start=1):
        out.append(' ZONE T="B1_T%d", I=%d, J=%d, K=1, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-8]=CELLCENTERED), '
                   'SOLUTIONTIME=%15.8E\n' % (it, nj + 1, nk + 1, t))
        for q in range(3):
            out += [' %.17E\n' % n[q] for n in nodes_]
        for q in range(5):
            out += [' %.17E\n' % c[q] for c in cells]
    with open(path, 'w') as f:
        f.write(''.join(out))


# ---------------------------------------------------------------- the files of a deck
def x24(N):
    """24-tetrahedron centroid and volume of the hexahedron of nodes N[a][b][c] (corner (i-1+a, j-1+b, k-1+c))"""
    c = [sum(N[a][b][e][d] for a in (0, 1) for b in (0, 1) for e in (0, 1)) / 8.0 for d in range(3)]
    faces = [[N[0][0][0], N[0][1][0], N[0][1][1], N[0][0][1]], [N[1][0][0], N[1][0][1], N[1][1][1], N[1][1][0]],
             [N[0][0][0], N[0][0][1], N[1][0][1], N[1][0][0]], [N[0][1][0], N[1][1][0], N[1][1][1], N[0][1][1]],
             [N[0][0][0], N[1][0][0], N[1][1][0], N[0][1][0]], [N[0][0][1], N[0][1][1], N[1][1][1], N[1][0][1]]]
    V = 0.0
    X = [0.0, 0.0, 0.0]
    for q in faces:
        m = [sum(p[d] for p in q) / 4.0 for d in range(3)]
        for e in range(4):
            a, b = q[e], q[(e + 1) % 4]
            u = [m[d] - c[d] for d in range(3)]
            s = [a[d] - c[d] for d in range(3)]
            t = [b[d] - c[d] for d in range(3)]
            v = abs(u[0] * (s[1] * t[2] - s[2] * t[1]) + u[1] * (s[2] * t[0] - s[0] * t[2])
                    + u[2] * (s[0] * t[1] - s[1] * t[0])) / 6.0
            V += v
            for d in range(3):
                X[d] += v * (c[d] + m[d] + a[d] + b[d]) / 4.0
    return [X[d] / V for d in range(3)], V


def read_cut(path):
    with open(path) as f:
        L = f.read().split('\n')
    out = {}
    i = 2
    for sec in ('PAIRS', 'CELLS', 'FACES', 'PIECES'):
        n = int(L[i].split()[1])
        out[sec] = [L[i + 1 + q].split() for q in range(n)]
        i += 1 + n
    return out


def bc_faces(path):
    """{(block, face): set of codes}"""
    out = {}
    with open(path) as f:
        for l in f:
            t = l.split()
            if len(t) == 6 and all(x.lstrip('-').isdigit() for x in t):
                out.setdefault((int(t[0]), int(t[4])), set()).add(int(t[5]))
    return out


def a20_owner(r):
    """the owner H of A20 at level r as geometry() builds it: its centre, its edges and its axes (unit vectors)"""
    h = 1.0 / (12 * r)
    c = [0.5137, 0.4871, 0.5063]
    hH = 0.8 * h
    nH = [max(2, rnd(L / hH)) for L in (0.5, 0.4, 0.4)]
    L = [nH[a] * hH for a in range(3)]
    R = rotation(*[a * (PI / 180.0) for a in (20.0, 15.0, 10.0)])
    return c, L, [[R[i][a] for i in range(3)] for a in range(3)]


# ---------------------------------------------------------------- states
def mms_periodic3d(x):
    """rho, u, v, w, p of the field periodic3d of test/unit/mms.f90 (test/2D/viscous/mms/mms_gen_fields.py)"""
    om = 2.0 * PI
    sx, cx = math.sin(om * x[0]), math.cos(om * x[0])
    sy, cy = math.sin(om * x[1]), math.cos(om * x[1])
    sz, cz = math.sin(om * x[2]), math.cos(om * x[2])
    return [1.0 + 0.1 * sx * cy * cz, 40.0 + 8.0 * sx * sy * cz, 30.0 + 8.0 * cx * cy * cz, 20.0 + 8.0 * cx * sy * sz,
            8000.0 + 800.0 * cx * sy * cz]


def bump_f(name, x):
    c = (0.5, 0.5, 0.5) if name == 'bump' else (0.55, 0.45, 0.0)
    return 0.2 * math.exp(-sum((x[d] - c[d]) ** 2 for d in range(3)) / 0.15 ** 2)


# the fronts of A20: the normal of their plane, H's x axis (n) or x (oblique to every face of H); the Mach numbers of
# the shocks
FRONTS = {'cn': 'n', 'co': 'x', 'sn': 'n', 'so': 'x', 'ss': 'n', 'rp': 'x'}
MACH = {'sn': 1.5, 'so': 1.5, 'ss': 2.95}


def shock(M):
    """rho, u, p behind a shock of Mach number M running into the gas at rest (RHO, P)"""
    W = M * math.sqrt(GAMMA * P / RHO)
    r21 = (GAMMA + 1.0) * M * M / ((GAMMA - 1.0) * M * M + 2.0)
    p21 = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (M * M - 1.0)
    return RHO * r21, W * (1.0 - 1.0 / r21), P * p21


def front_speed(name):
    """the speed of a front of FRONTS (m/s): the flow of a contact, the shock's; for rp a speed of reference only"""
    if name in ('cn', 'co'):
        return 100.0
    if name == 'rp':
        return 800.0
    return MACH[name] * math.sqrt(GAMMA * P / RHO)


def state(name, x, r=1):
    if name == 'walltemp':
        return [P / (RG * (LINT_T0 + WALLT_G * x[1])), 0.0, 0.0, 0.0, P]
    if name == 'walltempp':
        return [RHO, 0.0, 0.0, 0.0, RHO * RG * (LINT_T0 + WALLT_G * x[1])]
    if name == 'contact2':
        return [a + sum(b[d] * x[d] for d in range(3)) for a, b in CONTACT2] + [60.0, 30.0, 15.0, P]
    if name == 'react':
        sp = [l.split() for l in open(os.path.join(FER14, 'phase.txt')).read().split('\n')[1:] if l.strip()]
        y = [FER14_Y.get(s, 0.0) for s, _ in sp]
        y = [v / sum(y) for v in y]
        r = 8314.46261815324 * sum(v / float(w) for v, (_, w) in zip(y, sp))
        rho = P / (r * (REACT_T[0] + REACT_T[1] * bump_f('bump', x)))
        return [v * rho for v in y] + [0.0, 0.0, 0.0, P]
    if name == 'trace':
        c, L, ax = a20_owner(r)
        s = x[0] - (c[0] - 0.5 * L[0] * ax[0][0] - 1.0 / (12 * r))
        y = TRACE_Y if s < 0.0 else TRACE_Y * math.exp(-s / (0.3 / (12 * r)))
        sp = [0.0] * TRACE_SPECIES
        sp[3], sp[5], sp[8] = RHO * y, 0.767 * RHO, 0.233 * RHO
        return sp + state('linvel', x)[1:4] + [P * (1.0 + 0.02 * (x[0] + x[1] + x[2]))]
    if name == 'tc':
        # the plane x = (the centre of H's lower x face) - h_G, oblique to every face of H
        c, L, ax = a20_owner(r)
        s = x[0] - (c[0] - 0.5 * L[0] * ax[0][0] - 1.0 / (12 * r))
        nut = TC_NUT if s < 0.0 else TC_NUT * math.exp(-s / (0.3 / (12 * r)))
        return [RHO, 0.0, 0.0, 0.0, P, RHO * nut]
    if name in FRONTS:
        # the plane one h_G before the centre of H's lower x face
        c, L, ax = a20_owner(r)
        n = ax[0] if FRONTS[name] == 'n' else [1.0, 0.0, 0.0]
        p0 = [c[a] - 0.5 * L[0] * ax[0][a] - 1.0 / (12 * r) * n[a] for a in range(3)]
        s = sum((x[a] - p0[a]) * n[a] for a in range(3))
        if name == 'rp':
            return [12.0, 0.0, 0.0, 0.0, 1.0e6] if s < 0.0 else [1.2, 0.0, 0.0, 0.0, 1.0e4]
        if name in ('cn', 'co'):
            return [2.4 if s < 0.0 else 1.2, 100.0 * n[0], 100.0 * n[1], 100.0 * n[2], P]
        if s >= 0.0:
            return [RHO, 0.0, 0.0, 0.0, P]
        rho2, u2, p2 = shock(MACH[name])
        return [rho2, u2 * n[0], u2 * n[1], u2 * n[2], p2]
    if name.endswith('+nut'):
        s = state(name[:-4], x, r)
        f = bump_f(name[:-4], x) if name[:-4] in ('bump', 'bumpw') else 0.0
        return s + [s[0] * NUT0 * (1.0 + 20.0 * f)]
    if name == 'linnut':
        return [RHO, 0.0, 0.0, 0.0, P, RHO * (LINNUT_A + sum(LINNUT_G[d] * x[d] for d in range(3)))]
    if name == 'oblique':
        return [RHO, 60.0, 40.0, 20.0, P]
    if name == 'contact':
        return [1.3 + 1.1 * x[0] - 0.7 * x[1] + 0.5 * x[2], 60.0, 30.0, 15.0, P]
    if name == 'contact-x':
        return [0.3 + 1.1 * x[0], 60.0, 0.0, 0.0, P]
    if name == 'bump2':
        f = bump_f('bump', x)
        yb = BUMP2_Y[0] + BUMP2_Y[1] * f
        return [RHO * (1.0 + f) * (1.0 - yb), RHO * (1.0 + f) * yb, 0.0, 0.0, 0.0, P * (1.0 + 1.4 * f)]
    if name in ('bump', 'bumpw'):
        f = bump_f(name, x)
        return [RHO * (1.0 + f), 0.0, 0.0, 0.0, P * (1.0 + 1.4 * f)]
    if name == 'vortex':
        return vortex(x, 0.0)
    if name == 'shear0':
        return [1.0, 0.6 * US, 0.0, 0.0, 1.0e5]
    if name == 'vortexo':
        return vortex(x, 0.0, 0.5, 0.5, True)
    if name == 'vortexlm':
        return vortex(x, 0.0, 0.5, 0.5, True, VLM)
    if name == 'obliquelm':
        return [RHO] + list(OBLIQUE_LM) + [P]
    if name == 'pulse1d':
        f = 0.2 * math.exp(-((x[0] - 0.5) / 0.5) ** 2)
        return [RHO * (1.0 + f), 0.0, 0.0, 0.0, P * (1.0 + 1.4 * f)]
    if name == 'quadx':
        return [RHO, 0.0, 0.0, 0.0, P * (1.0 + 0.2 * ((x[0] - 2.0) / 2.0) ** 2)]
    if name == 'uniform':
        return [RHO, 0.0, 0.0, 0.0, P]
    if name == 'wallvel':
        return [RHO, WALLV_G * x[1], 0.0, 0.0, P]
    if name == 'shearv':
        return [RHO, SHEARV_A * math.cos(2.0 * PI * x[1]), 0.0, 0.0, P]
    if name == 'mms':
        return mms_periodic3d(x)
    if name == 'linrad':
        return [RHO, LINRAD_U0, LINRAD_A * x[1], LINRAD_A * x[2], P]
    if name == 'radx':
        s = LINRAD_A + RADX_E * x[0]
        return [RHO, LINRAD_U0, s * x[1], s * x[2], P]
    if name == 'pois':
        return [RHO, POIS_U0 + POIS_B * (x[1] ** 2 + x[2] ** 2), 0.0, 0.0, P]
    if name == 'axshear':
        return [RHO, AXS_U0 + AXS_B * math.sqrt(x[1] ** 2 + x[2] ** 2), 0.0, 0.0, P]
    if name == 'linvel':
        return [RHO] + [LINVEL_U0[i] + sum(LINVEL_GRAD[i][j] * x[j] for j in range(3)) for i in range(3)] + [P]
    if name == 'linvelsym':
        return [RHO] + [LINVS_U0[i] + sum(LINVS_GRAD[i][j] * x[j] for j in range(3)) for i in range(3)] + [P]
    if name in ('lintemp', 'linvelt'):
        u = state('linvel', x)[1:4] if name == 'linvelt' else [0.0, 0.0, 0.0]
        return [RHO] + u + [RHO * RG * (LINT_T0 + sum(LINT_G[d] * x[d] for d in range(3)))]
    raise SystemExit('unknown state ' + name)


# the isentropic vortex tube along z (beta 5, R 0.08, free stream (1, 0.5, 0.25), rho = p = 1), in units of rho_ref =
# 1 kg/m3, p_ref = 1e5 Pa (velocity unit sqrt(p_ref / rho_ref)); GAMMA = cp / (cp - R) of test/common/Air
VX0, VY0, VBETA, VR = 0.2, 0.45, 5.0, 0.08
VINF = (1.0, 0.5, 0.25)
VLM = 1.0e-2                                        # vortexlm: the velocities of vortexo times VLM
OBLIQUE_LM = (0.3, 0.2, 0.1)                        # obliquelm: m/s, Mach 1.1e-3
GAMMA = 1004.5 / (1004.5 - 8314.46261815324 / 28.970418)
US = math.sqrt(1.0e5)


def vortex(x, t, x0=VX0, y0=VY0, periodic=False, s=1.0):
    """the state at x and time t (s) of the vortex started at (x0, y0); periodic: in the unit cube periodic in x, y;
    s: every velocity times s, the temperature dip times s^2 (the same vortex at a Mach number s times lower)"""
    xc, yc = x0 + s * VINF[0] * US * t, y0 + s * VINF[1] * US * t
    if periodic:
        X = ((x[0] - xc + 0.5) % 1.0 - 0.5) / VR
        Y = ((x[1] - yc + 0.5) % 1.0 - 0.5) / VR
    else:
        X = (x[0] - xc) / VR
        Y = (x[1] - yc) / VR
    ex = math.exp(0.5 * (1.0 - X * X - Y * Y))
    u = s * (VINF[0] - VBETA / (2 * PI) * Y * ex)
    v = s * (VINF[1] + VBETA / (2 * PI) * X * ex)
    Tt = 1.0 - (GAMMA - 1.0) * (s * VBETA) ** 2 / (8.0 * GAMMA * PI ** 2) * ex * ex
    rho = Tt ** (1.0 / (GAMMA - 1.0))
    return [rho, u * US, v * US, s * VINF[2] * US, rho * Tt * 1.0e5]


# ---------------------------------------------------------------- the MOSE case
def exact_fills_x(src, dst, Hb, Gb, hpos, gpos):
    """bc.txt src -> dst with the donors of every 105 record (of the owner Hb) replaced so that each ghost layer takes
    the value of a field linear in x at the ghost's position: hpos {(b, i, j, k): x of the owner's cells}, gpos {(b, i, j,
    k): x of the eligible cells of G (the value each stands for)}"""
    guide = {1: (1, 0, 0), 2: (-1, 0, 0), 3: (0, 1, 0), 4: (0, -1, 0), 5: (0, 0, 1), 6: (0, 0, -1)}
    cand = sorted((x, key) for key, x in gpos.items())
    xs = [c[0] for c in cand]

    def donors(t):
        import bisect
        q = bisect.bisect_left(xs, t)
        if q < len(xs) and xs[q] == t:
            return [(cand[q][1], 1.0)]
        if q == 0 or q == len(xs):
            raise SystemExit('exact fills: no cells of G on both sides of x = %.6f' % t)
        (xa, ka), (xb, kb) = cand[q - 1], cand[q]
        return [(ka, (xb - t) / (xb - xa)), (kb, (t - xa) / (xb - xa))]

    L = open(src).read().split('\n')
    out, n = [], 0
    while n < len(L):
        t = L[n].split()
        if len(t) == 6 and all(v.lstrip('-').isdigit() for v in t) and int(t[5]) == 105 and int(t[0]) == Hb:
            b, i, j, k, f = (int(v) for v in t[:5])
            g = guide[f]
            x1 = hpos[(b, i, j, k)]
            x2 = hpos[(b, i + g[0], j + g[1], k + g[2])]
            lay = [donors(2.0 * x1 - x2), donors(3.0 * x1 - 2.0 * x2)]
            out.append(L[n])
            cnt = [int(v) for v in L[n + 1].split()]
            out.append('%8d%8d' % (len(lay[0]), len(lay[1])))
            for d in lay:
                for key, w in d:
                    out.append('%8d%8d%8d%8d%24.16E' % (key + (w,)))
            n += 2 + sum(cnt)
            continue
        out.append(L[n])
        n += 1
    open(dst, 'w').write('\n'.join(out))


def periodic_k(d):
    zones = [l for l in open(d + '/INPUT/ic.tec') if l.lstrip().startswith('ZONE')]
    nk = int(zones[1].split('K=')[1].split(',')[0]) - 1
    L = open(d + '/INPUT/cut.txt').read().split('\n')
    i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
    ret = {tuple(int(v) for v in L[n].split()[:4]) for n in range(i + 1, i + 1 + int(L[i].split()[1]))
           if L[n].split()[4] == '2'}
    i = next(n for n, l in enumerate(L) if l.startswith('FACES'))
    listed = {tuple(int(v) for v in L[n].split()[:5]) for n in range(i + 1, i + 1 + int(L[i].split()[1]))}
    out, n = [], 0
    for l in open(d + '/INPUT/bc.txt').read().split('\n'):
        t = l.split()
        out.append(l)
        if len(t) == 6 and t[0] == '2' and t[4] in ('5', '6') and t[5] == '400':
            b, ci, cj, ck, f = (int(v) for v in t[:5])
            if (2, ci, cj, 1) in ret or (2, ci, cj, nk) in ret:
                continue
            if (2, 3, ci, cj, 0) in listed or (2, 3, ci, cj, nk) in listed:
                continue
            out[-1] = '%8d%8d%8d%8d%8d%8d' % (b, ci, cj, ck, f, 201)
            out.append('%8d%8d%8d%8d%8d%8d%8d%8d%8d' % (2, ci, cj, nk + 1 - ck, 11 - f, 1, 0, 0, 1))
            n += 1
    open(d + '/INPUT/bc.txt', 'w').write('\n'.join(out))
    if n == 0:
        sys.exit('periodic-k: no record joined')
    print('periodic-k: %d records of 201' % (2 * n))


def table_k(d, T):
    """the conductivity of the transport table of a case (INPUT/transport.dat) at T, linear between its rows"""
    rows = []
    for l in open(os.path.join(d, 'INPUT', 'transport.dat')):
        t = l.split()
        if len(t) == 3:
            try:
                rows.append((float(t[0]), float(t[2])))
            except ValueError:
                pass
    for (t0, k0), (t1, k1) in zip(rows, rows[1:]):
        if t0 <= T <= t1:
            return k0 + (k1 - k0) * (T - t0) / (t1 - t0)
    raise SystemExit('the temperature %g is outside the transport table of %s' % (T, d))


def symmetry(d, faces):
    out, n, m = [], 0, 0
    for l in open(d + '/INPUT/bc.txt').read().split('\n'):
        t = l.split()
        if len(t) == 6 and t[5] in ('300', '400') and (faces == 'all' or (faces == 'y0' and t[4] == '3')):
            n += t[5] == '400'
            m += t[5] == '300'
            l = l[:-3] + '300'
        out.append(l)
    open(d + '/INPUT/bc.txt', 'w').write('\n'.join(out))
    if n + m == 0:
        sys.exit('symmetry: no record of 400 or 300 on the faces ' + faces)
    print('symmetry: %d records rewritten, %d symmetry already' % (n, m))


def extrapolation(d, faces):
    if faces != 'lateral':
        sys.exit('extrapolation: faces lateral only')
    out, n = [], 0
    for l in open(d + '/INPUT/bc.txt').read().split('\n'):
        t = l.split()
        if len(t) == 6 and t[5] == '300' and t[4] in ('3', '4', '5', '6'):
            n += 1
            l = l[:-3] + '400'
        out.append(l)
    open(d + '/INPUT/bc.txt', 'w').write('\n'.join(out))
    if n == 0:
        sys.exit('extrapolation: no record of 300 on the faces ' + faces)
    print('extrapolation: %d records rewritten' % n)


def kfaces(d, code):
    if code != '300':
        sys.exit('kfaces: 300 only')
    out, n = [], 0
    for l in open(d + '/INPUT/bc.txt').read().split('\n'):
        t = l.split()
        if len(t) == 6 and t[5] == '0' and t[4] in ('5', '6'):
            n += 1
            l = l[:-3] + '300'
        out.append(l)
    open(d + '/INPUT/bc.txt', 'w').write('\n'.join(out))
    if n == 0:
        sys.exit('kfaces: no record of 0 on the k faces')
    print('kfaces: %d records rewritten' % n)


def walls(d, code, faces, value=None):
    """value: of 302 the wall temperature, of 301 the heat flux into the gas (0: adiabatic)"""
    out, n = [], 0
    for l in open(d + '/INPUT/bc.txt').read().split('\n'):
        t = l.split()
        if len(t) == 6 and t[5] == '300' and (faces == 'all' or (faces == 'y0' and t[4] == '3')):
            out.append(l[:-3] + '%3d' % code)
            out.append('  %.17E,  0.0,  0.0' % (value if value is not None else 0.0))
            n += 1
            continue
        out.append(l)
    open(d + '/INPUT/bc.txt', 'w').write('\n'.join(out))
    if n == 0:
        sys.exit('walls: no record of 300 on the faces ' + faces)
    print('walls: %d records of %d' % (n, code))


def fer14(d):
    for f in ('phase.txt', 'thermo.dat', 'chemistry-info.txt', 'chemistry-Arrhenius.dat'):
        p = os.path.join(d, 'INPUT', f)
        if os.path.lexists(p):
            os.remove(p)
        os.symlink(os.path.abspath(os.path.join(FER14, f)), p)
    sp = [l.split()[0] for l in open(os.path.join(FER14, 'phase.txt')).read().split('\n')[1:] if l.strip()]
    rows = [elements(s) for s in sp]
    with open(os.path.join(d, 'INPUT', 'composition.txt'), 'w') as f:
        f.write('3\nH\nO\nAR\n\ncomposition\n')
        f.write(''.join('%d %d %d\n' % (r.get('H', 0), r.get('O', 0), r.get('AR', 0)) for r in rows))


def elements(s):
    """the atoms of a species name: AR, then an element of one capital letter and an optional count"""
    if s == 'AR':
        return {'AR': 1}
    out, i = {}, 0
    while i < len(s):
        e, i = s[i], i + 1
        n = ''
        while i < len(s) and s[i].isdigit():
            n, i = n + s[i], i + 1
        out[e] = out.get(e, 0) + int(n or 1)
    return out


def gas(d, species):
    air = os.path.join(HERE, '..', '..', '..', 'common', 'Air')
    T = open(os.path.join(air, 'thermo.dat')).read().split('\n')
    z = next(n for n, l in enumerate(T) if l.startswith('ZONE'))
    rows = [l for l in T[z + 1:] if l.strip()]
    out = T[:z]
    for s in species:
        out += ['ZONE T="%s"' % s.split(':')[0]] + rows
    for f in ('phase.txt', 'thermo.dat'):
        if os.path.lexists(os.path.join(d, 'INPUT', f)):
            os.remove(os.path.join(d, 'INPUT', f))
    with open(os.path.join(d, 'INPUT', 'phase.txt'), 'w') as f:
        f.write('ideal-gas phase\n' + ''.join('%s %s\n' % tuple(s.split(':')) for s in species))
    with open(os.path.join(d, 'INPUT', 'thermo.dat'), 'w') as f:
        f.write('\n'.join(out) + '\n')


def transport_linear(path):
    with open(path, 'w') as f:
        f.write('TITLE = "Transport Properties"\nVARIABLES = "Temperature", "Viscosity", "Conductivity"\n')
        f.write('ZONE T="Air"\nI=10000, F=POINT\n')
        for t in range(1, 10001):
            f.write('%.1f %.17e %.17e\n' % (t, LINT_MU0 * t / LINT_T0, LINT_K0 * t / LINT_T0))


def transport_gas(src, d):
    """INPUT/transport.dat of the case d: the one zone of the table src under the name of each species of its phase"""
    T = open(src).read().split('\n')
    z = next(n for n, l in enumerate(T) if l.startswith('ZONE'))
    rows = [l for l in T[z + 1:] if l.strip()]
    out = T[:z]
    for l in open(os.path.join(d, 'INPUT', 'phase.txt')).read().split('\n')[1:]:
        if l.strip():
            out += ['ZONE T="%s"' % l.split()[0]] + rows
    p = os.path.join(d, 'INPUT', 'transport.dat')
    if os.path.lexists(p):
        os.remove(p)
    with open(p, 'w') as f:
        f.write('\n'.join(out) + '\n')


def transport_scaled(src, path, factor):
    """the transport table src with its viscosity and conductivity times factor"""
    out = []
    for l in open(src):
        t = l.split()
        try:
            v = [float(x) for x in t]
        except ValueError:
            v = None
        out.append('%.1f %.17e %.17e' % (v[0], v[1] * factor, v[2] * factor) if v is not None and len(v) == 3
                   else l.rstrip('\n'))
    open(path, 'w').write('\n'.join(out) + '\n')


def case(name, r, faces, sname, cdir):
    own = sname.endswith('-own')
    if own:
        sname = sname[:-len('-own')]
    exact = sname.endswith('-exact')
    if exact:
        sname = sname[:-len('-exact')]
    blocks, _, _ = geometry(name, r, faces)
    src = os.path.join(HERE, '%s-r%d' % (name, r))
    bcfile, cutfile = os.path.join(src, 'bc-%s.txt' % faces), os.path.join(src, 'cut.txt')
    one = not os.path.exists(cutfile)
    cut = {'PAIRS': [['0', '1']], 'CELLS': [], 'FACES': [], 'PIECES': []} if one else read_cut(cutfile)
    bcf = bc_faces(bcfile)
    Hb, Gb = int(cut['PAIRS'][0][0]), int(cut['PAIRS'][0][1])
    cls, grp, vo, xc = {}, {}, {}, {}
    for t in cut['CELLS']:
        key = (int(t[0]), int(t[1]), int(t[2]), int(t[3]))
        cls[key], grp[key], vo[key] = int(t[4]), int(t[5]), float(t[6])
        xc[key] = [float(t[7]), float(t[8]), float(t[9])]
    members = {}
    for key, g in grp.items():
        if g:
            members.setdefault(g, []).append(key)
    gx, gv = {}, {}
    for g, mem in members.items():
        gv[g] = sum(vo[m] for m in mem)
        gx[g] = [sum(vo[m] * xc[m][d] for m in mem) / gv[g] for d in range(3)]
    special = {k for k in cls if cls[k] != 0 or grp[k]}
    rows, svals = [], []
    hpos, gpos = {}, {}
    nv = len(state(sname, [0.5, 0.5, 0.5]))
    for b, nd in enumerate(blocks, 1):
        nk, nj, ni = len(nd) - 1, len(nd[0]) - 1, len(nd[0][0]) - 1
        two_d = nk == 1
        cutf = [f for f in range(1, 7) if bcf.get((b, f), set()) & {105, 106}]
        vals = [[] for _ in range(nv)]
        for k in range(1, nk + 1):
            for j in range(1, nj + 1):
                for i in range(1, ni + 1):
                    N = [[[nd[k - 1 + c][j - 1 + bb][i - 1 + a] for c in (0, 1)] for bb in (0, 1)] for a in (0, 1)]
                    x, V = x24(N)
                    h = (V ** (1.0 / 3.0)) if not two_d else math.sqrt(V / max(1e-300, (
                        abs(N[0][0][1][2] - N[0][0][0][2]) + abs(N[1][0][1][2] - N[1][0][0][2])
                        + abs(N[0][1][1][2] - N[0][1][0][2]) + abs(N[1][1][1][2] - N[1][1][0][2])) / 4.0))
                    key = (b, i, j, k)
                    side = min(i - 1, ni - i, j - 1, nj - j) if two_d else min(i - 1, ni - i, j - 1, nj - j, k - 1,
                                                                                nk - k)
                    vu = vown = V
                    if b == Gb:
                        c, g = cls.get(key, 0), grp.get(key, 0)
                        if c == 2:
                            reg = 'G retired'
                            vu = vown = 0.0
                        elif g:
                            reg = 'G grouped'
                            x, vu, vown = gx[g], gv[g], vo[key]
                        elif c == 1:
                            reg = 'G cut'
                            x, vu, vown = xc[key], vo[key], vo[key]
                        else:
                            near = any((b, i + a1, j + a2, k + a3) in special
                                       for a1 in (-1, 0, 1) for a2 in (-1, 0, 1) for a3 in (-1, 0, 1))
                            reg = 'G band' if near else 'G regular'
                        reg += ' (side %d)' % side if side < 3 else ''
                    else:
                        lay = 99
                        for f in cutf:
                            lay = min(lay, [i - 1, ni - i, j - 1, nj - j, k - 1, nk - k][f - 1])
                        reg = 'H layer %d' % (lay + 1) if lay < 2 else 'H inner'
                        if b != Hb:
                            reg = 'other'
                    if b == Hb:
                        hpos[key] = x[0]
                    elif b == Gb and cls.get(key, 0) != 2:
                        if not grp.get(key, 0) or min(members[grp[key]], key=lambda m: (m[0], m[3], m[2], m[1])) == key:
                            gpos[key] = x[0]
                    s = state(sname, xc[key] if own and b == Gb and grp.get(key, 0) else x, r)
                    for q in range(nv):
                        vals[q].append(s[q])
                    rows.append('%d %d %d %d %s|%.17e %.17e %.17e %.17e %.17e %.17e\n'
                                % (b, i, j, k, reg, vu, vown, h, x[0], x[1], x[2]))
        svals.append(vals)
    os.makedirs(os.path.join(cdir, 'INPUT'), exist_ok=True)
    ns = SPECIES.get(sname.split('+')[0], 1)
    write_mesh(os.path.join(cdir, 'INPUT', 'ic.tec'), blocks,
               (['rho%d' % (s + 1) for s in range(ns)] + ['u', 'v', 'w', 'p'] + ['rhoNuTilde'] * (nv - 4 - ns), svals))
    if exact:
        if sname != 'contact-x':
            raise SystemExit('exact fills: the state contact-x only')
        exact_fills_x(bcfile, os.path.join(cdir, 'INPUT', 'bc.txt'), Hb, Gb, hpos, gpos)
    else:
        shutil.copyfile(bcfile, os.path.join(cdir, 'INPUT', 'bc.txt'))
    if not one:
        shutil.copyfile(cutfile, os.path.join(cdir, 'INPUT', 'cut.txt'))
    if faces == 'steady':
        write_inflow(os.path.join(cdir, 'inflow.dat'), blocks[0])
    with open(os.path.join(cdir, 'regions.txt'), 'w') as f:
        f.write('# H %d G %d state %s\n' % (Hb, Gb, sname))
        f.write(''.join(rows))
    n1 = sum(1 for k in cls if cls[k] == 1)
    n2 = sum(1 for k in cls if cls[k] == 2)
    print('%s r=%d %s %s: H %d G %d: %d cut, %d retired, %d groups, %d pieces, %d faces' % (
        name, r, faces, sname, Hb, Gb, n1, n2, len(members), len(cut['PIECES']), len(cut['FACES'])))


if __name__ == '__main__':
    a = sys.argv[1:]
    if len(a) == 6 and a[0] == 'case':
        case(a[1], int(a[2]), a[3], a[4], a[5])
    elif len(a) == 5 and a[0] == 'atlas':
        atlas(a[1], int(a[2]), a[3], a[4])
    elif len(a) == 2 and a[0] == 'periodic-k':
        periodic_k(a[1])
    elif len(a) == 3 and a[0] == 'symmetry':
        symmetry(a[1], a[2])
    elif len(a) == 3 and a[0] == 'extrapolation':
        extrapolation(a[1], a[2])
    elif len(a) == 3 and a[0] == 'kfaces':
        kfaces(a[1], a[2])
    elif len(a) in (4, 5) and a[0] == 'walls':
        v = None
        if len(a) == 5:
            if a[4] == 'T0':
                v = LINT_T0 if a[2] == '302' else None
            else:
                v = -table_k(a[1], LINT_T0) * WALLT_G if a[4] == 'kG' else float(a[4])
        walls(a[1], int(a[2]), a[3], v)
    elif len(a) == 2 and a[0] == 'fer14':
        fer14(a[1])
    elif len(a) >= 3 and a[0] == 'gas':
        gas(a[1], a[2:])
    elif len(a) == 3 and a[0] == 'transport-gas':
        transport_gas(a[1], a[2])
    elif len(a) == 4 and a[0] == 'transport-scaled':
        transport_scaled(a[1], a[2], float(a[3]))
    elif len(a) == 2 and a[0] == 'transport-linear':
        transport_linear(a[1])
    else:
        raise SystemExit(__doc__)

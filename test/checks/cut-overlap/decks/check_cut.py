#!/usr/bin/env python3
"""The measures and verdicts of the cut-overlap gates, from case folders of make_deck.py run by MOSE (regions.txt,
INPUT/ic.tec, INPUT/cut.txt, OUTPUT/diagnostic.tec or field.tec, run.log). Each mode prints its figures and a line
"[ok  ]" or "[FAIL]" per verdict; the exit status is 1 when a verdict fails.

usage: check_cut.py <mode> <case>... [options]
  freestream [-t <bound>] <case>...   one residual of a uniform state (rest or a uniform flow): per region, max over the cells of
                           |R_q| V_upd / (F_q h^2) of each conserved q, F_q the scale of q's flux in the state; for a
                           closed cell R = F . (sum of its outward area vectors) / V_upd, so this is the closure defect
                           of the cell in units of h^2. Bound 3.7e-12, every region. At rest also the step ratio below.
                           With -t (a plane one cell thick, h the side in the plane) in units of V / h, the area of a
                           face across the plane, bound <bound>.
  contact [-b <band>] <case>...   one residual of a linear density carried by a uniform flow at uniform pressure:
                           |d rho/dt + u . grad rho| / (|u| |grad rho|) per region (the unit of every contact leg: u .
                           grad rho vanishes as the flow turns normal to the gradient, the error of a fill does not),
                           over the cells two or more from the outer faces of G (closer, a stencil holds a ghost cell
                           of an outer face, whose linear extrapolation of T and p is not linear in rho, or the face's
                           flux of the cell). Exact part (G regular, G band, H inner) bound 6e-11. Band part (G cut,
                           G grouped, H layers 1-2): with the linear fill of the 105 ghosts (cut-overlap-fill =
                           linear, the default, read from the case's input.ini) exact too, bound 6e-11; with the
                           convex fill bound <band> (default 0.25), its blends being first order where a donor is
                           dropped.
  contact106 <bound> <case>...   the contact of contact-x on B, whose cut block has 106 faces: per region over every
                           cell, the outer faces of the cut block included (the band next to its 106 face lies on
                           them), but only the regions of the cut: G band and H layer 2 at most 6e-11; G cut, G grouped
                           and H layer 1 at most <bound> (6e-11 with the linear fill of the 105 ghosts; with the
                           convex one and the fills ATLAS writes about 3 times its measured figure, 0.22; with the
                           exact fills of the state contact-x-exact, 6e-11, either fill). G regular and H inner are
                           printed, not gated: next to the faces x = 0 of the owner and x = 1 of the cut block,
                           normal to the flow, the regular scheme's one-sided stencils are not exact for a linear
                           field.
  late <case>...           the boundary records whose ghost cells are filled after the retired cells (the summary line
                           of run.log, on a retired cell and beside one) against the count from INPUT/bc.txt and
                           INPUT/cut.txt by the rule of Mark_Late_Records: on a retired cell (not 102, 105, 106, 410);
                           beside one, the second cell along the face of 103, 104, 301, 302, 400, 503-506, the second
                           and third of the codes of the default branch (502 among them), the cell next to the opposite
                           k face of 200 on a 3-D mesh; 101 and 201 are not counted here (a deck with them stops).
  drift <tol> [-m <mtol> | -n] <case>...   the run's totals of mass and energy (own open volumes, retired cells left
                           out) against INPUT/ic.tec: relative drift bound <tol>, the solution finite. With -m (a
                           periodic cube, whose total momentum is conserved) also each momentum component: the change
                           of its total over the sum of |rho u_i| V at the end, bound <mtol>. With -n the mass only (a
                           wall at a fixed temperature takes or gives heat).
  drift-vs <factor> <one block> <case>   as drift, the bound <factor> times the one block's own drift (the larger of
                           mass and energy), the one block finite too.
  finite <case>...         the solution finite.
  onedim <bound> <case>...   a flow along x only (C: pulse1d, quadx): max over the cells (retired cells left out) of
                           |v| and |w| over max |u|, bound <bound>; per region the largest of |v|, |w|.
  implicit <tol> <case> <explicit case>   one residual of Spalart-Allmaras at rest, uniform density, pressure and
                           nu~ (make_deck.py's uniform+nut) on B with the wall y = 0 (301): the run with the point-
                           implicit factor of a steady step (the default) and the run without it (point-implicit =
                           false). Each rate of rho nu~ (the increment over the step) of the first is that of the
                           second divided by 1 + dt 2 cw1 fw nu~ / d^2 (SA_Source_Blk, SA_Source_Cut), d the distance
                           from the wall y = 0 of the point where the state of the cell stands (the mean of its nodes;
                           the centroid of the open part of a cut cell, of a group for its members), fw at rest at that
                           distance: per region, max of the relative miss of rate_explicit / rate - 1 against dt 2 cw1
                           fw nu~ / d^2, bound <tol>.
  ramp <tol> <factor> <case> <plain case>   one residual with cfl-rise-threshold set and without: the step of every
                           cell (not retired) of the first is <factor> (the iteration over the threshold) times that of
                           the second, relative miss bound <tol>.
  wallheat <exact> <fill> <fill regions> <case>   one residual of the state walltemp (at rest, uniform pressure, a
                           linear temperature in y, so no convective flux) with Navier-Stokes on B, the wall y = 0 at
                           its temperature (302), slip walls elsewhere (300), a constant conductivity k: the energy rate
                           is the conduction alone, whose closed form is zero in every cell (the flux of a uniform
                           k grad T through the closed open polyhedron), the wall face of a cell at y = 0 carrying
                           k G times the y component of its open area. Per region, the cells at y = 0 apart, max over
                           the cells of the lower half (their position below y = 0.5; a slip wall at y = 1 takes no
                           heat) of |rate| V_upd / (k G h^2). Bound <fill> in the regions of the list <fill regions>
                           (an item may carry its own bound), <exact> in every other. Printed: the cut cell in no group
                           whose wall face is the least open, its rate V against k G A_y (A_y its open wall area).
  closure [-s] [-e <etol>] <tol> heat|stress|sym <case> [<twin>]   one residual of walltempp (heat), wallvel (stress)
                           or linvelsym (sym) with Navier-Stokes and its twin (the same with the viscosity, the
                           conductivity and the heat flux of a wall 301 scaled down, make_deck.py transport-scaled):
                           every cell of the cut block beside its faces y = 0 (a wall, or for sym a symmetry plane;
                           their open areas in its sums) and two or more cells from its other outer faces, the residual
                           of the energy (heat) or of the momentum (stress, sym) less the twin's over k G, mu G or
                           |tau| times h^2, and for sym the energy less the twin's less tau : grad u V over |tau| |u|
                           h^2 (bound <etol>, <tol> without it): zero but for round-off; per class (whole, cut,
                           grouped), bound <tol>; with -s the whole cells are printed, not gated.
  wall [-s] <tol> heat|stress|tw <case>   one residual at cfl 1e-13 (the walls of the state as it starts) of walltemp
                           (heat), walltempp (tw) or wallvel (stress) with Navier-Stokes, the wall y = 0 (302 at
                           LINT_T0, or 301; tw: 301 heating the gas by -k G), the other outer faces symmetry: from
                           OUTPUT/wall.tec, on every face y = 0 of a cell that is not retired, the heat flux into the
                           gas against its closed form -k G (k of the case's table at LINT_T0, G = WALLT_G), the
                           traction of the gas on the wall against (mu G, 0, 0) (mu at LINT_T0, G = WALLV_G), or the
                           wall temperature that 301 estimates against LINT_T0 (exact with the conductivity of the table
                           constant), the miss over k G, mu G or G h; per class of the cell (whole, cut, grouped: a
                           member of a group), bound <tol>; with -s the whole cells are printed, not gated.
                           Printed too: the ratio farthest from 1, over the cut cells and the members of groups, of
                           the distances from the wall of the cell's centre (the mean of its nodes) and of the point
                           where its state stands: a wall gradient over the first distance misses by that ratio less 1.
  species [-b <band>] <case>...   one residual of contact2 (two species of different molar masses, each partial
                           density linear, their fractions varying; uniform flow and pressure): the rate of each
                           species from the field after the step, (rho_s - rho_s at the start) / dt (diagnostic.tec
                           holds their sum), against -u . grad rho_s, the error over |u| |grad rho_s| (the unit of
                           contact); the parts and bounds of contact.
  same <tol> <case> <reference case>   two converged steady runs of the same flow: per region the largest difference of
                           rho, u, v, w, p over the reference's largest rho, largest |u| and largest dynamic pressure
                           rho |u|^2 / 2 (p), retired cells left out, bound <tol>.
  chemistry <factor> <itol> <case> <twin case>   steps of the reacting gas of test/1D/Fer14 (make_deck.py's react)
                           on a cut mesh and on the cube alone (the twin): the totals over the open volumes (retired
                           cells left out) of the mass and of each element (H, O, Ar: the atoms of each species from its
                           name, its molar mass from INPUT/phase.txt) against INPUT/ic.tec; the relative drift of the
                           mass and of each element of several species (the chemistry step's own, on the twin too) at
                           most <factor> times the twin's, that of an element of one species alone (Ar: no reaction
                           touches it, so its total is the transport's) at most <itol>; every group's members one state
                           (field.tec, every variable but cut_class); printed the water formed, its total over the
                           hydrogen's at the start.
  merge <tol> <case>...    one residual (a steady forward-Euler step) from a state whose two members of a group differ:
                           the state after the set-up is the field less the step's increment (diagnostic.tec holds
                           -R dt / V_upd), each group's members one state; per group, the change of the total over
                           its members' open volumes against INPUT/ic.tec of the mass and of every row beyond the
                           pressure (rho times the turbulence variable), over the sum of their magnitudes: bound
                           <tol> (the set-up's merge takes the volume-weighted mean of the conserved variables).
  positive <case>...       the solution finite, at the run's time-threshold, rho and p positive in every cell.
  fronts <factor> <convex case> <linear case> [...]   a front of make_deck.py (FRONTS: contacts cn, co, shocks sn, so,
                           ss) crossing the cut, the same run with the two fills of the 105 ghosts: over the cells
                           next to the cut (G band, cut and grouped, all of H) three or more from the outer faces of G,
                           the overshoot of rho and of p, (largest - the exact upper bound of the problem) / the jump
                           (for p at a contact / p), and the undershoot, (the lower bound - least) / the jump, printed.
                           Contacts: where the convex fill does not overshoot (at most 1e-12), the linear fill does not
                           either. Shocks: the linear fill's overshoot at most <factor> times the convex fill's, plus
                           1e-12. Undershoots are printed only.
  rsum <tol> [-m <mtol>] <case>...   one residual in a closed box: |sum R V| / sum |R V| of mass and energy, bound
                           <tol>; with -m (a periodic cube) the same of each momentum component, bound <mtol>.
  viscous <exact> <band> [-e <exact> <fill> <fill regions> [-l <linear regions>]] <ns case> <euler case> [...]
                           one residual of the state linvel or linrad (a uniform viscous stress tau) with Navier-Stokes
                           and with the Euler equations: the viscous part of each cell's momentum residual, the
                           difference of the two, is tau . (sum of its outward area vectors), zero for a closed cell
                           (linrad: also in a wedge about x, whose k faces turn the velocity). Per region, max over
                           the cells two or more from the outer faces of G of |R_v| V_upd / (|tau| h^2) (|tau| the
                           Frobenius norm, mu of the case's transport table at the temperature of the state). The
                           axisymmetric states radx, pois and axshear (a stress that is not uniform): |R_v - div tau|,
                           div tau and |tau| at the cell's position (viscous_field). Bound
                           <band> in H layer 1 (the faces between two of its cells take a tangential gradient from the
                           ghost cells of the 105 faces, convex blends, not exact for a linear field), <exact> in every
                           other region (the pieces and the open faces of the cut cells and groups among them). With -e
                           also the energy row: the work of the stress, whose rate per cell is div(tau . u) = tau : grad u
                           (tau uniform, u linear), exact when each face takes the velocity of its centroid; per region
                           the miss in units of |tau| |u| h^2 (u at the cell), bound <fill> in the regions of the list
                           <fill regions> (as in viscous-t, an item may carry its own bound), <exact> in every other.
                           <band> and the bounds of <fill regions> hold for a case whose input.ini sets the convex fill
                           of the 105 ghosts (cut-overlap-fill = convex); with the linear one (the default) the
                           momentum's <exact> holds in every region, the energy's <exact> in every region but those of
                           the list <linear regions> (items <region>=<bound>; an item without a bound takes <exact>).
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
                           The bounds of <fill regions> hold for a case whose input.ini sets the convex fill of the 105
                           ghosts (cut-overlap-fill = convex); with the linear one (the default) <exact> in every region.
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
                           its own bound, <region>=<bound>. The bounds of <fill regions> hold for a case whose
                           input.ini sets the convex fill of the 105 ghosts (cut-overlap-fill = convex); with the
                           linear one (the default) <exact> in every region.
  stable <case>...         the shear shearv decaying in a run that writes its solution every few steps
                           (OUTPUT/field<n>.tec): per region and over the whole mesh (the retired cells left out),
                           the largest |u| at the start (INPUT/ic.tec) and at each solution in turn, which must never
                           grow (to 1e-12 relative), every solution finite.
  mixture <tol> <mtol> <case>...   a gas of several species of the table of test/common/Air (h = cp T each, the molar
                           masses of INPUT/phase.txt): the relative drift of the total mass of each species, of the
                           total energy (sum rho_s (cp - R_s) T + rho |u|^2 / 2, open volumes, the retired cells left
                           out) at most <tol>, and the change of the total of each component of the momentum over the
                           sum of its magnitudes at most <mtol>, between INPUT/ic.tec and OUTPUT/field.tec.
  mms <bound> <case>...    the manufactured field periodic3d (make_deck.py's state mms, held by the source of
                           MOSE_mms) on the levels of one deck, coarse to fine: per region and variable (rho, u, v, w,
                           p) the L1 error (weighted by the open volume, the retired cells left out) at the position
                           of each cell over the variable's amplitude (0.1, 8, 8, 8, 800), and the order between
                           consecutive levels, log(e1 / e2) / log(h1 / h2) with h the mean of h over the region; the
                           order of the two finest levels at least <bound> for every variable in every region.
  mms-ratio <c> <o> <one block> <pair>...   the field periodic3d as for mms, each argument the levels of one deck
                           (case folders joined by commas, coarse to fine), the one block G1 first: over the cut
                           layer of G (G band, G cut, G grouped as one set) the pair's L1 error of u, v and w (weighted
                           by the open volume, at the position of each cell) over the one block's in the cells that
                           contain the pair's positions (the same cells of G, the same weights), at the finest level
                           at most <c>, and the order of that ratio between the two finest levels, log(q1 / q2) /
                           log(h1 / h2), at least <o> (0: the order of the one block). G regular the same, printed,
                           not gated; the pair's own orders per region, printed.
  mms-truncation <bound> <ns> <euler>...   the viscous part of one residual of the field periodic3d (make_deck.py's
                           state mms, MOSE without its source) on the levels of one deck, coarse to fine: per level a
                           Navier-Stokes case and its Euler twin (the same state, ghost cells and convective fluxes);
                           per cell E = |R_ns - R_euler - D| V_upd / (F h^2), D the divergence of the viscous flux of
                           the field at the cell's position (momentum: div tau, the largest component; energy:
                           div (tau . u + k grad T)), F the scale of the viscous flux (mu 8 2 pi; that times |(40, 30,
                           20)| plus k 2 pi 800 / R): the sum of the errors of the cell's face fluxes per h^2 of face
                           area, the quadrature of the exact flux O(h^3) in a whole cell. The viscosity and the
                           conductivity of the transport table must be constant. Over the cut layer (G band, G cut,
                           G grouped, H layer 1: the cells whose faces are band faces or pieces) the mean of E of the
                           momentum and of the energy at each level, and the order between consecutive levels (h the
                           mean h of the layer); the order of the two finest levels at least <bound>. Per region
                           the same figures, printed, not gated.
  order <pair> <one block> <r> [<bound>]   the vortex tube in the periodic cube: rho at the position of each cell
                           against the exact vortex at the final time (run.log); L1 (weighted by the open volume) per
                           region of the pair and of the one block in the same cells of G (G regular) or in its cells
                           inside H (the other regions); with <bound>, the ratio pair / one block of every region at
                           most <bound>.
  orderlm <pair> <one block> <r> [<bound>]   the same for the low-Mach vortex (make_deck.py's vortexlm), the errors
                           of rho, of the velocity (|u - u_exact|) and of p; the velocity's also over VLM sqrt(1e5)
                           m/s (the vortex's velocity unit); with <bound>, the velocity's ratio of every region at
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
# |u| |grad rho| of the two states (make_deck.py): the unit of the error of the contact legs
NORM = {'contact': math.sqrt(60.0 ** 2 + 30.0 ** 2 + 15.0 ** 2) * math.sqrt(1.1 ** 2 + 0.7 ** 2 + 0.5 ** 2),
        'contact-x': 60.0 * 1.1}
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


def one_residual(folder, contact, thin=False):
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
                e = abs(rate - EXACT[state]) / NORM[state]
            else:
                q = 'mass' if n == rn else ('energy' if n.lower() in ('rhoe', 'rho_e', 'e') else 'mom')
                area = geo[kk]['vu'] / geo[kk]['h'] if thin else geo[kk]['h'] ** 2
                e = abs(rate) * geo[kk]['vu'] / (scale[q] * area)
            key = (r, n)
            if key not in worst or e > worst[key][0]:
                worst[key] = (e, kk)
    return worst, dts, state, geo


def freestream(folders, thin=None):
    bound = thin if thin is not None else 3.7e-12
    for folder in folders:
        worst, dts, state, geo = one_residual(folder, False, thin is not None)
        name = os.path.basename(os.path.normpath(folder))
        w = max(worst.values())
        verdict(w[0] <= bound, '%s, %s: max |R| V / (F %s) = %.2e at %s (bound %g)' % (
            name, state, 'V / h' if thin is not None else 'h^2', w[0], w[1], bound))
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


def numerics_key(folder, key, default, section='[MOSE-Numerics]'):
    """the value of key in section of the case's input.ini, or default"""
    sec = None
    for l in open(os.path.join(folder, 'input.ini')):
        t = l.split(';')[0].split('#')[0].strip()
        if t.startswith('['):
            sec = t
        elif sec == section and '=' in t and t.split('=')[0].strip() == key:
            return t.split('=', 1)[1].strip()
    return default


def contact(folders, band=0.25):
    for folder in folders:
        worst, _, state, _ = one_residual(folder, True)
        name = os.path.basename(os.path.normpath(folder))
        bb = band if numerics_key(folder, 'cut-overlap-fill', 'linear') == 'convex' else 6e-11
        part = {'exact': [], 'band': []}
        for (r, _), (e, kk) in worst.items():
            if '(side 0)' in r or '(side 1)' in r:
                continue
            base = r.split(' (')[0]
            if base in ('G regular', 'G band', 'H inner'):
                part['exact'].append((e, kk, r))
            elif base in ('G cut', 'G grouped', 'H layer 1', 'H layer 2'):
                part['band'].append((e, kk, r))
        for p, bound in (('exact', 6e-11), ('band', bb)):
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


def drift(tol, folders, mtol=None, mass_only=False):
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
        for q, a, b in (('mass', m0, m1), ('energy', e0, e1))[:1 if mass_only else 2]:
            d = abs(b - a) / a
            verdict(d <= tol, '%s: relative drift of the total %s %.2e (bound %g)' % (name, q, d, tol))
        if mtol is not None:
            t0, _ = momentum(ic, reg, geo, rho_name(n0))
            t1, a1 = momentum(fi, reg, geo, rho_name(n1))
            for i, q in enumerate(('x', 'y', 'z')):
                d = abs(t1[i] - t0[i]) / a1[i] if a1[i] > 0.0 else 0.0
                verdict(a1[i] > 0.0 and d <= mtol, '%s: change of the total %s-momentum over sum |rho u_%s| V %.2e '
                        '(bound %g)' % (name, q, q, d, mtol))


def mixture(tol, mtol, folders):
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        reg, geo, _ = regions(folder)
        sp = [l.split() for l in open(os.path.join(folder, 'INPUT', 'phase.txt')).read().split('\n')[1:] if l.strip()]
        rs = [RU / float(w) for _, w in sp]
        ic, n0 = read_tec(os.path.join(folder, 'INPUT', 'ic.tec'))
        fi, n1, fin = finite_field(folder)
        verdict(fin, '%s: the solution is finite' % name)
        if not fin:
            continue
        c0 = ['rho%d' % (s + 1) for s in range(len(sp))]
        c1 = [n for n in n1 if n.startswith('rho') and n[3:].strip('()').isdigit()]

        def tot(cv, cols):
            m, e, t, a = [0.0] * len(sp), 0.0, [0.0] * 3, [0.0] * 3
            for kk, val in cv.items():
                if reg[kk].startswith('G retired'):
                    continue
                v = geo[kk]['vo']
                rho = [val[c] for c in cols]
                T = val['p'] / sum(r * R for r, R in zip(rho, rs))
                u = [val['u'], val['v'], val['w']]
                for s in range(len(sp)):
                    m[s] += rho[s] * v
                e += (sum(r * (CP - R) for r, R in zip(rho, rs)) * T + 0.5 * sum(rho) * sum(x * x for x in u)) * v
                for i in range(3):
                    t[i] += sum(rho) * u[i] * v
                    a[i] += abs(sum(rho) * u[i] * v)
            return m, e, t, a
        m0, e0, t0, _ = tot(ic, c0)
        m1, e1, t1, a1 = tot(fi, c1)
        for s in range(len(sp)):
            d = abs(m1[s] - m0[s]) / m0[s]
            verdict(d <= tol, '%s: relative drift of the total mass of %s %.2e (bound %g)' % (name, sp[s][0], d, tol))
        d = abs(e1 - e0) / e0
        verdict(d <= tol, '%s: relative drift of the total energy %.2e (bound %g)' % (name, d, tol))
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


def centres(path):
    """the mean of the eight nodes of each cell of a Tecplot BLOCK file"""
    lines = open(path).read().split('\n')
    out, n = {}, 1
    b = 0
    while n < len(lines):
        s = lines[n].strip()
        if not s.startswith('ZONE'):
            n += 1
            continue
        b += 1
        ni, nj, nk = (int(s.split(c + '=')[1].split(',')[0]) for c in (' I', ' J', ' K'))
        nn = ni * nj * nk
        toks = []
        m = n + 1
        while len(toks) < 3 * nn:
            toks += lines[m].split()
            m += 1
        xyz = [[float(v) for v in toks[c * nn:(c + 1) * nn]] for c in range(3)]
        for k in range(1, nk):
            for j in range(1, nj):
                for i in range(1, ni):
                    ids = [(i - 1 + a) + ni * ((j - 1 + bb) + nj * (k - 1 + cc))
                           for a in (0, 1) for bb in (0, 1) for cc in (0, 1)]
                    out[(b, i, j, k)] = [sum(xyz[c][q] for q in ids) / 8.0 for c in range(3)]
        n = m
    return out


def implicit(tol, folder, explicit):
    name = os.path.basename(os.path.normpath(folder))
    reg, geo, _ = regions(folder)
    cp, names = read_tec(os.path.join(folder, 'OUTPUT', 'diagnostic.tec'))
    ce, _ = read_tec(os.path.join(explicit, 'OUTPUT', 'diagnostic.tec'))
    ic, n0 = read_tec(os.path.join(folder, 'INPUT', 'ic.tec'))
    cen = centres(os.path.join(folder, 'INPUT', 'ic.tec'))
    s0 = ic[(1, 1, 1, 1)]
    rho = s0[rho_name(n0)]
    mu = mu_of(folder, s0['p'] / (rho * RG))
    nt = [n for n in names if n not in ('dt', 'beta')][5]
    worst, fmin = {}, 1.0
    for kk, val in cp.items():
        r = reg[kk]
        if r.startswith('G retired'):
            continue
        d = geo[kk]['x'][1] if r.startswith('G cut') or r.startswith('G grouped') else cen[kk][1]
        _, cfi = sa_source(rho, mu, ic[kk]['rhoNuTilde'] / rho, d)
        a = val['dt'] * cfi
        fmin = min(fmin, 1.0 / (1.0 + a))
        got = (ce[kk][nt] / ce[kk]['dt']) / (val[nt] / val['dt']) - 1.0
        e = abs(got - a) / a
        key = r.split(' (side')[0]
        if key not in worst or e > worst[key][0]:
            worst[key] = (e, kk)
    print('  %s: the point-implicit factor from %.3f to 1' % (name, fmin))
    for key in sorted(worst):
        e, kk = worst[key]
        verdict(e <= tol, '%s: %s max relative miss of the factor %.2e at %s (bound %g)' % (name, key, e, kk, tol))


def ramp(tol, factor, folder, plain):
    name = os.path.basename(os.path.normpath(folder))
    reg, _, _ = regions(folder)
    cr, _ = read_tec(os.path.join(folder, 'OUTPUT', 'diagnostic.tec'))
    cq, _ = read_tec(os.path.join(plain, 'OUTPUT', 'diagnostic.tec'))
    worst = {}
    for kk, val in cr.items():
        r = reg[kk]
        if r.startswith('G retired'):
            continue
        e = abs(val['dt'] - factor * cq[kk]['dt']) / (factor * cq[kk]['dt'])
        key = r.split(' (side')[0]
        if key not in worst or e > worst[key][0]:
            worst[key] = (e, kk)
    for key in sorted(worst):
        e, kk = worst[key]
        verdict(e <= tol, '%s: %s max |dt - %g dt_plain| / (%g dt_plain) %.2e at %s (bound %g)'
                % (name, key, factor, factor, e, kk, tol))


def k_of(folder, T):
    """the conductivity of the transport table of a case at T, linear between its rows"""
    rows = []
    with open(os.path.join(folder, 'INPUT', 'transport.dat')) as f:
        for l in f:
            t = l.split()
            if len(t) == 3:
                try:
                    rows.append((float(t[0]), float(t[2])))
                except ValueError:
                    pass
    for (t0, k0), (t1, k1) in zip(rows, rows[1:]):
        if t0 <= T <= t1:
            return k0 + (k1 - k0) * (T - t0) / (t1 - t0)
    raise SystemExit('the temperature %g is outside the transport table of %s' % (T, folder))


def wallheat(exact, fill_regions, folder):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    G = make_deck.WALLT_G
    name = os.path.basename(os.path.normpath(folder))
    reg, geo, _ = regions(folder)
    cv, names = read_tec(os.path.join(folder, 'OUTPUT', 'diagnostic.tec'))
    k = k_of(folder, make_deck.LINT_T0)
    en = [n for n in names if n.lower() in ('rhoe', 'rho_e', 'e')][0]
    L = open(os.path.join(folder, 'INPUT', 'cut.txt')).read().split('\n')
    i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
    cls = {}
    for n in range(i + 1, i + 1 + int(L[i].split()[1])):
        t = L[n].split()
        cls[tuple(int(v) for v in t[:4])] = (int(t[4]), int(t[5]))
    i = next(n for n, l in enumerate(L) if l.startswith('FACES'))
    ay = {}
    for n in range(i + 1, i + 1 + int(L[i].split()[1])):
        t = L[n].split()
        if t[1] == '2' and t[3] == '0':
            ay[(int(t[0]), int(t[2]), 1, int(t[4]))] = abs(float(t[6]))
    worst, least = {}, None
    for kk, val in cv.items():
        r = reg[kk]
        if r.startswith('G retired') or geo[kk]['x'][1] > 0.5:
            continue
        q = val[en] / val['dt'] * geo[kk]['vu']
        e = abs(q) / (k * G * geo[kk]['h'] ** 2)
        key = r.split(' (side')[0] + (' (at the wall)' if kk[2] == 1 else '')
        if key not in worst or e > worst[key][0]:
            worst[key] = (e, kk)
        if kk in ay and cls.get(kk, (0, 0)) == (1, 0) and (least is None or ay[kk] < ay[least[0]]):
            least = (kk, q)
    for key in sorted(worst):
        e, kk = worst[key]
        bound = fill_regions.get(key, exact)
        verdict(e <= bound, '%s: %s max |rate| V / (k G h^2) = %.2e at %s (bound %g)' % (name, key, e, kk, bound))
    if least:
        kk, q = least
        print('  %s: the cut cell %s, open wall area %.4e (%.4f h^2): rate V %.6e W against k G A_y %.6e W: the '
              'heat it gives the wall over the closed form k G A_y %.6f if its other faces are exact' % (
                  name, kk, ay[kk], ay[kk] / geo[kk]['h'] ** 2, q, k * G * ay[kk], (k * G * ay[kk] - q) /
                  (k * G * ay[kk])))


def wall_faces(path):
    """the cell-centred values of the zones of a wall file: {(block, i, j, k, face): {name: value}}"""
    lines = open(path).read().split('\n')
    names = lines[0].split('=', 1)[1].replace('"', ' ').split()
    zones, cur = [], None
    for l in lines[1:]:
        s = l.strip()
        if s.startswith('ZONE'):
            t = s.split('T =')[1].split(',')[0].strip().strip('"')
            dims = [int(s.split(' %s=' % q)[1].split(',')[0]) for q in ('I', 'J', 'K')]
            cur = [int(t[1:t.index('F')]), int(t[t.index('F') + 1:]), dims, []]
            zones.append(cur)
        elif s and cur is not None:
            cur[3].extend(s.split())
    out = {}
    for b, face, d, toks in zones:
        nn = d[0] * d[1] * d[2]
        nc = [max(1, n - 1) for n in d]
        vals = [float(v) for v in toks]
        pos = 3 * nn
        var = {}
        for nm in names[3:]:
            var[nm] = vals[pos:pos + nc[0] * nc[1] * nc[2]]
            pos += nc[0] * nc[1] * nc[2]
        for k in range(nc[2]):
            for j in range(nc[1]):
                for i in range(nc[0]):
                    n = i + nc[0] * (j + nc[1] * k)
                    out[(b, i + 1, j + 1, k + 1, face)] = {v: var[v][n] for v in var}
    return out


def wall(tol, kind, folder, shown=False):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    name = os.path.basename(os.path.normpath(folder))
    reg, geo, _ = regions(folder)
    L = open(os.path.join(folder, 'INPUT', 'cut.txt')).read().split('\n')
    i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
    cls = {}
    for n in range(i + 1, i + 1 + int(L[i].split()[1])):
        t = L[n].split()
        cls[tuple(int(v) for v in t[:4])] = (int(t[4]), int(t[5]))
    T0 = make_deck.LINT_T0
    if kind == 'heat':
        scale = k_of(folder, T0) * make_deck.WALLT_G
    elif kind == 'tw':
        scale = make_deck.WALLT_G
    else:
        scale = mu_of(folder, T0) * make_deck.WALLV_G
    cen = centres(os.path.join(folder, 'INPUT', 'ic.tec'))
    worst, ratio = {}, (1.0, None)
    for (b, i, j, k, face), v in wall_faces(os.path.join(folder, 'OUTPUT', 'wall.tec')).items():
        if face != 3:
            continue
        c, g = cls.get((b, i, j, k), (0, 0))
        if c == 2:
            continue
        key = 'grouped' if g > 0 else ('cut' if c == 1 else 'whole')
        if key != 'whole':
            q = cen[(b, i, j, k)][1] / geo[(b, i, j, k)]['x'][1]
            if abs(q - 1.0) > abs(ratio[0] - 1.0):
                ratio = (q, (b, i, j, k))
        if kind == 'heat':
            e = abs(v['qw'] + scale) / scale
        elif kind == 'tw':
            e = abs(v['Tw'] - T0) / (scale * geo[(b, i, j, k)]['h'])
        else:
            e = math.sqrt((v['tauX'] - scale) ** 2 + v['tauY'] ** 2 + v['tauZ'] ** 2) / scale
        if key not in worst or e > worst[key][0]:
            worst[key] = (e, (b, i, j, k))
    what = {'heat': 'heat flux', 'tw': 'temperature', 'stress': 'traction'}[kind]
    for key in ('whole', 'cut', 'grouped'):
        if key not in worst:
            continue
        e, kk = worst[key]
        if key == 'whole' and shown:
            print('         not gated: %s: the %s of the wall at y = 0, whole cells: largest miss %.2e at %s'
                  % (name, what, e, kk))
        else:
            verdict(e <= tol, '%s: the %s of the wall at y = 0, %s cells: largest miss %.2e at %s (bound %g)'
                    % (name, what, key, e, kk, tol))
    if ratio[1] is not None:
        print('         %s: distance from the wall of the centre over that of the state, farthest from 1: %.3f at %s'
              % (name, ratio[0], ratio[1]))


def closure(tol, kind, ns, eu=None, etol=None, shown=False):
    """the residual of the cells of the cut block beside its faces 3 (y = 0) and two or more cells from its other outer
    faces: each sums the fluxes of its faces, the face y = 0 with its open area, less those of the twin eu (the same
    case with the viscosity, the conductivity and the heat flux of 301 scaled down: the same ghost cells and convective
    fluxes). heat (walltempp, the wall 302 at LINT_T0 or 301 heating by -k G): the energy, zero; stress (wallvel, the
    wall 301 or 302): the momentum, zero; sym (linvelsym, the face y = 0 a symmetry plane): the momentum, zero, and the
    energy less tau : grad u V. Per class of cell (whole, cut, grouped), the largest over the flux scale (k G, mu G,
    |tau|; the energy of sym over |tau| |u|) times h^2"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    name = os.path.basename(os.path.normpath(ns))
    reg, geo, _ = regions(ns)
    cut = make_deck.read_cut(os.path.join(ns, 'INPUT', 'cut.txt'))
    gb = int(cut['PAIRS'][0][1])
    cls = {tuple(int(v) for v in r[:4]): (int(r[4]), int(r[5])) for r in cut['CELLS']}
    bcf = make_deck.bc_faces(os.path.join(ns, 'INPUT', 'bc.txt'))
    outer = [f for f in range(1, 7) if bcf.get((gb, f), set()) - {105, 106}]
    if 3 not in outer:
        verdict(False, '%s: no outer face 3 on the cut block %d' % (name, gb))
        return
    dm = [max(kk[q + 1] for kk in reg if kk[0] == gb) for q in range(3)]
    cn, names = read_tec(os.path.join(ns, 'OUTPUT', 'diagnostic.tec'))
    ce = read_tec(os.path.join(eu, 'OUTPUT', 'diagnostic.tec'))[0] if eu else None
    cons = [n for n in names if n not in ('dt', 'beta')]
    rn = rho_name(cons)
    en = [n for n in cons if n.lower() in ('rhoe', 'rho_e', 'e')][0]
    mom = [n for n in cons if n != rn and n != en]
    T0 = make_deck.LINT_T0
    if kind == 'heat':
        scale = k_of(ns, T0) * make_deck.WALLT_G
    elif kind == 'stress':
        scale = mu_of(ns, T0) * make_deck.WALLV_G
    else:
        A = make_deck.LINVS_GRAD
        ic, n0 = read_tec(os.path.join(ns, 'INPUT', 'ic.tec'))
        s0 = ic[(1, 1, 1, 1)]
        mu = mu_of(ns, s0['p'] / (s0[rho_name(n0)] * RG))
        div = A[0][0] + A[1][1] + A[2][2]
        tau = [[mu * (A[i][j] + A[j][i]) - (2.0 / 3.0 * mu * div if i == j else 0.0) for j in range(3)]
               for i in range(3)]
        scale = math.sqrt(sum(tau[i][j] ** 2 for i in range(3) for j in range(3)))
        work = sum(tau[i][j] * A[i][j] for i in range(3) for j in range(3))

    def rate(c, kk, n):
        return c[kk][n] / c[kk]['dt']

    worst, count = {}, {}
    for kk in cn:
        b, i, j, k = kk
        if b != gb or j != 1 or cls.get(kk, (0, 0))[0] == 2:
            continue
        gap = {1: i - 1, 2: dm[0] - i, 4: dm[1] - j, 5: k - 1, 6: dm[2] - k}
        if any(gap[f] < 2 for f in outer if f != 3):
            continue
        c, g = cls.get(kk, (0, 0))
        key = 'grouped' if g > 0 else ('cut' if c == 1 else 'whole')
        count[key] = count.get(key, 0) + 1
        vh = geo[kk]['vu'] / geo[kk]['h'] ** 2
        es = []
        if kind == 'heat':
            es.append(('energy', abs(rate(cn, kk, en) - (rate(ce, kk, en) if ce else 0.0)) * vh / scale))
        else:
            es.append(('momentum', max(abs(rate(cn, kk, n) - rate(ce, kk, n)) for n in mom) * vh / scale))
        if kind == 'sym':
            x = geo[kk]['x']
            u = [make_deck.LINVS_U0[q] + sum(A[q][d] * x[d] for d in range(3)) for q in range(3)]
            un = math.sqrt(sum(v * v for v in u))
            es.append(('energy', abs(rate(cn, kk, en) - rate(ce, kk, en) - work) * vh / (scale * un)))
        for what, e in es:
            w = (key, what)
            if w not in worst or e > worst[w][0]:
                worst[w] = (e, kk)
    print('         %s: cells beside y = 0 and two or more from the other outer faces: %s'
          % (name, ', '.join('%s %d' % (q, count.get(q, 0)) for q in ('whole', 'cut', 'grouped'))))
    for (key, what) in sorted(worst):
        e, kk = worst[(key, what)]
        bound = etol if (kind == 'sym' and what == 'energy' and etol is not None) else tol
        if key == 'whole' and shown:
            print('         not gated: %s: %s closure of the whole cells beside y = 0: largest %.2e at %s'
                  % (name, what, e, kk))
            continue
        verdict(e <= bound, '%s: %s closure of the %s cells beside y = 0: largest %.2e at %s (bound %g)'
                % (name, what, key, e, kk, bound))


def species(folders, band=0.25):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        reg, geo, _ = regions(folder)
        cv, _ = read_tec(os.path.join(folder, 'OUTPUT', 'diagnostic.tec'))
        ic, n0 = read_tec(os.path.join(folder, 'INPUT', 'ic.tec'))
        fi, n1, fin = finite_field(folder)
        verdict(fin, '%s: the solution is finite' % name)
        if not fin:
            continue
        bb = band if numerics_key(folder, 'cut-overlap-fill', 'linear') == 'convex' else 6e-11
        cols = [n for n in n1 if n.startswith('rho') and n[3:].strip('()').isdigit()]
        u = [ic[(1, 1, 1, 1)][q] for q in ('u', 'v', 'w')]
        for s, (c0, c1) in enumerate(zip(['rho1', 'rho2'], cols)):
            ex = -sum(u[d] * make_deck.CONTACT2[s][1][d] for d in range(3))
            scale = math.sqrt(sum(x * x for x in u)) * math.sqrt(sum(x * x for x in make_deck.CONTACT2[s][1]))
            part = {'exact': [], 'band': []}
            for kk, val in cv.items():
                r = reg[kk]
                if r.startswith('G retired') or '(side 0)' in r or '(side 1)' in r:
                    continue
                e = abs((fi[kk][c1] - ic[kk][c0]) / val['dt'] - ex) / scale
                base = r.split(' (')[0]
                if base in ('G regular', 'G band', 'H inner'):
                    part['exact'].append((e, kk, r))
                elif base in ('G cut', 'G grouped', 'H layer 1', 'H layer 2'):
                    part['band'].append((e, kk, r))
            for p, bound in (('exact', 6e-11), ('band', bb)):
                e, kk, r = max(part[p])
                verdict(e <= bound, '%s: species %d, %s part max %.2e (%s, %s) (bound %g)'
                        % (name, s + 1, p, e, r, kk, bound))


def same(tol, folder, ref):
    name = os.path.basename(os.path.normpath(folder))
    reg, _, _ = regions(folder)
    a, na, fa = finite_field(folder)
    b, nb, fb = finite_field(ref)
    verdict(fa and fb, '%s: both solutions finite' % name)
    if not (fa and fb):
        return
    rn = rho_name(nb)
    live = [kk for kk in b if not reg[kk].startswith('G retired')]
    um = max(math.sqrt(sum(b[kk][q] ** 2 for q in ('u', 'v', 'w'))) for kk in live)
    scale = {rn: max(b[kk][rn] for kk in live), 'u': um, 'v': um, 'w': um,
             'p': max(0.5 * b[kk][rn] * sum(b[kk][q] ** 2 for q in ('u', 'v', 'w')) for kk in live)}
    worst = {}
    for kk in live:
        key = reg[kk].split(' (side')[0]
        for q, s in scale.items():
            e = abs(a[kk][rho_name(na) if q == rn else q] - b[kk][q]) / s
            if key not in worst or e > worst[key][0]:
                worst[key] = (e, kk, q)
    for key in sorted(worst):
        e, kk, q = worst[key]
        verdict(e <= tol, '%s: %s largest difference from %s %.2e (%s at %s) (bound %g)'
                % (name, key, os.path.basename(os.path.normpath(ref)), e, q, kk, tol))


def chemistry_drifts(folder):
    """(finite, the relative drift of the total mass, {element: relative drift}, the species, their atoms, the regions,
    the positions, the initial and final fields, the final field's names) of a run of the state react"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    reg, geo, _ = regions(folder)
    ic, n0 = read_tec(os.path.join(folder, 'INPUT', 'ic.tec'))
    fi, n1, fin = finite_field(folder)
    sp = [l.split() for l in open(os.path.join(folder, 'INPUT', 'phase.txt')).read().split('\n')[1:] if l.strip()]
    atoms = [make_deck.elements(s) for s, _ in sp]
    if not fin:
        return fin, None, None, sp, atoms, reg, geo, ic, fi, n1
    c0 = ['rho%d' % (s + 1) for s in range(len(sp))]
    c1 = [n for n in n1 if n.startswith('rho') and n[3:].strip('()').isdigit()]
    els = sorted({e for a in atoms for e in a})

    def tot(cv, cols):
        m, el = 0.0, {e: 0.0 for e in els}
        for kk, val in cv.items():
            if reg[kk].startswith('G retired'):
                continue
            v = geo[kk]['vo']
            for (s, w), a, c in zip(sp, atoms, cols):
                m += val[c] * v
                for e, n in a.items():
                    el[e] += n * val[c] / float(w) * v
        return m, el
    m0, e0 = tot(ic, c0)
    m1, e1 = tot(fi, c1)
    return fin, abs(m1 - m0) / m0, {e: abs(e1[e] - e0[e]) / e0[e] for e in els}, sp, atoms, reg, geo, ic, fi, n1


def chemistry(factor, itol, folder, twin):
    name = os.path.basename(os.path.normpath(folder))
    fin, dm, de, sp, atoms, reg, geo, ic, fi, n1 = chemistry_drifts(folder)
    tfin, tm, tde = chemistry_drifts(twin)[:3]
    verdict(fin and tfin, '%s: the solution and its twin\'s finite' % name)
    if not (fin and tfin):
        return
    verdict(dm <= factor * tm, '%s: relative drift of the total mass %.2e, the cube alone %.2e (bound %g times it)'
            % (name, dm, tm, factor))
    for e in sorted(de):
        if sum(1 for a in atoms if e in a) == 1:
            verdict(de[e] <= itol, '%s: relative drift of the total of the element %s %.2e, the cube alone %.2e '
                    '(bound %g)' % (name, e, de[e], tde[e], itol))
        else:
            verdict(de[e] <= factor * tde[e], '%s: relative drift of the total of the element %s %.2e, the cube alone '
                    '%.2e (bound %g times it)' % (name, e, de[e], tde[e], factor))
    c0 = ['rho%d' % (s + 1) for s in range(len(sp))]
    c1 = [n for n in n1 if n.startswith('rho') and n[3:].strip('()').isdigit()]
    iw = [s for s, _ in sp].index('H2O')
    ih = [s for s, _ in sp].index('H2')
    w = sum(fi[kk][c1[iw]] * geo[kk]['vo'] for kk in fi if not reg[kk].startswith('G retired'))
    h = sum(ic[kk][c0[ih]] * geo[kk]['vo'] for kk in ic if not reg[kk].startswith('G retired'))
    print('  %s: water formed %.3e kg, over the hydrogen at the start %.3e' % (name, w, w / h))
    L = open(os.path.join(folder, 'INPUT', 'cut.txt')).read().split('\n')
    i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
    grp = {}
    for n in range(i + 1, i + 1 + int(L[i].split()[1])):
        t = L[n].split()
        if int(t[5]) != 0:
            grp.setdefault(int(t[5]), []).append(tuple(int(v) for v in t[:4]))
    state = [n for n in n1 if n != 'cut_class']
    differ = [g for g, mem in grp.items() if any(fi[c][v] != fi[mem[0]][v] for c in mem for v in state)]
    verdict(not differ, '%s: the members of every group one state (%d groups; differing: %s)'
            % (name, len(grp), differ[:5] if differ else 'none'))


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


def onedim(bound, folders):
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        reg, _, _ = regions(folder)
        fi, names, fin = finite_field(folder)
        verdict(fin, '%s: the solution is finite' % name)
        if not fin:
            continue
        cells = [(k, v) for k, v in fi.items() if not reg[k].startswith('G retired')]
        umax = max(abs(v['u']) for _, v in cells)
        vmax = max(abs(v['v']) for _, v in cells)
        wmax = max(abs(v['w']) for _, v in cells)
        per = {}
        for k, v in cells:
            per[reg[k]] = max(per.get(reg[k], 0.0), abs(v['v']), abs(v['w']))
        print('  %s: max |u| %.4e, max |v| %.4e, max |w| %.4e; per region max(|v|, |w|): %s'
              % (name, umax, vmax, wmax, ', '.join('%s %.2e' % (r, per[r]) for r in sorted(per))))
        ratio = max(vmax, wmax) / umax if umax > 0.0 else float('inf')
        verdict(ratio <= bound, '%s: max(|v|, |w|) / max |u| = %.4e (bound %g)' % (name, ratio, bound))


def positive(folders):
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        reg, _, _ = regions(folder)
        fi, names, fin = finite_field(folder)
        verdict(fin, '%s: the solution is finite' % name)
        if not fin:
            continue
        t = final_time(folder)
        tt = float(numerics_key(folder, 'time-threshold', 'nan', '[MOSE-Parameters]'))
        verdict(t is not None and t >= tt * (1.0 - 1e-9), '%s: final time %s (time-threshold %.6e)'
                % (name, '%.6e' % t if t is not None else '-', tt))
        rn = rho_name(names)
        cells = [(k, v) for k, v in fi.items() if not reg[k].startswith('G retired')]
        kr, vr = min(cells, key=lambda c: c[1][rn])
        kp, vp = min(cells, key=lambda c: c[1]['p'])
        verdict(vr[rn] > 0.0 and vp['p'] > 0.0, '%s: least rho %.4e (%s, %s), least p %.4e (%s, %s): positive'
                % (name, vr[rn], reg[kr], kr, vp['p'], reg[kp], kp))


def front_bounds(st):
    """the exact bounds (lower, upper) of rho and of p of the front st of make_deck.py"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck as md
    if st in ('cn', 'co'):
        return (1.2, 2.4), (md.P, md.P)
    if st == 'rp':
        return (1.2, 12.0), (1.0e4, 1.0e6)
    r2, _, p2 = md.shock(md.MACH[st])
    return (md.RHO, r2), (md.P, p2)


def front_extremes(folder):
    """{'rho over', 'rho under', 'p over', 'p under': (fraction of the jump, cell)} next to the cut, or None"""
    reg, _, st = regions(folder)
    fi, names, fin = finite_field(folder)
    if not fin:
        return None, st
    rn = rho_name(names)
    near = [(k, v) for k, v in fi.items() if '(side' not in reg[k] and reg[k] in
            ('G band', 'G cut', 'G grouped', 'H layer 1', 'H layer 2', 'H inner')]
    out = {}
    for q, n, (lo, hi) in zip(('rho', 'p'), (rn, 'p'), front_bounds(st)):
        d = hi - lo if hi > lo else lo
        kx, vx = max(near, key=lambda c: c[1][n])
        kn, vn = min(near, key=lambda c: c[1][n])
        out[q + ' over'] = ((vx[n] - hi) / d, kx)
        out[q + ' under'] = ((lo - vn[n]) / d, kn)
    return out, st


def fronts(factor, pairs):
    for conv, lin in pairs:
        name = os.path.basename(os.path.normpath(lin))
        ec, st = front_extremes(conv)
        el, _ = front_extremes(lin)
        verdict(ec is not None and el is not None, '%s: both fills finite' % name)
        if ec is None or el is None:
            continue
        for lab, e in (('convex', ec), ('linear', el)):
            print('         %-7s rho +%.2e / -%.2e  p +%.2e / -%.2e  (largest rho at %s)' % (
                lab, e['rho over'][0], e['rho under'][0], e['p over'][0], e['p under'][0], e['rho over'][1]))
        for q in ('rho', 'p'):
            oc, ol = max(0.0, ec[q + ' over'][0]), max(0.0, el[q + ' over'][0])
            if st in ('cn', 'co'):
                if oc <= 1e-12:
                    verdict(ol <= 1e-12, '%s: overshoot of %s %.2e with the linear fill, none with the convex one: '
                            'none (1e-12)' % (name, q, ol))
                else:
                    print('  [    ] %s: overshoot of %s %.2e linear, %.2e convex: the convex fill overshoots, no rule'
                          % (name, q, ol, oc))
            else:
                verdict(ol <= factor * oc + 1e-12, '%s: overshoot of %s %.2e with the linear fill, %.2e with the '
                        'convex one (bound %g x)' % (name, q, ol, oc, factor))


def rsum(tol, folders, mtol=None):
    for folder in folders:
        name = os.path.basename(os.path.normpath(folder))
        reg, geo, _ = regions(folder)
        cv, names = read_tec(os.path.join(folder, 'OUTPUT', 'diagnostic.tec'))
        rn = rho_name(names)
        rows = [(q, tol) for q in names if q == rn or q.lower() in ('rhoe', 'rho_e', 'e')]
        if mtol is not None:
            rows += [(q, mtol) for q in ('rhou', 'rhov', 'rhow')]
        for n, bound in rows:
            s = a = 0.0
            for kk, val in cv.items():
                if reg[kk].startswith('G retired') or val['dt'] == 0.0:
                    continue
                r = val[n] / val['dt'] * geo[kk]['vo']
                s += r
                a += abs(r)
            d = abs(s) / a if a > 0 else 0.0
            verdict(d <= bound, '%s: |sum R V| / sum |R V| of %s = %.2e (bound %g)' % (name, n, d, bound))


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


def viscous_field(md, state, x):
    """(du_i/dx_j, div tau / mu) at x of a state of the viscous closure (uniform density and temperature)"""
    z = (0.0, 0.0, 0.0)
    if state == 'linvel':
        return md.LINVEL_GRAD, z
    if state == 'linrad':
        a = md.LINRAD_A
        return ((0.0, 0.0, 0.0), (0.0, a, 0.0), (0.0, 0.0, a)), z
    if state == 'radx':
        e = md.RADX_E
        s = md.LINRAD_A + e * x[0]
        return ((0.0, 0.0, 0.0), (e * x[1], s, 0.0), (e * x[2], 0.0, s)), (2.0 / 3.0 * e, 0.0, 0.0)
    if state == 'pois':
        b = md.POIS_B
        return ((0.0, 2.0 * b * x[1], 2.0 * b * x[2]), z, z), (4.0 * b, 0.0, 0.0)
    if state == 'axshear':
        b, r = md.AXS_B, math.sqrt(x[1] ** 2 + x[2] ** 2)
        return ((0.0, b * x[1] / r, b * x[2] / r), z, z), (b / r, 0.0, 0.0)
    raise SystemExit('viscous: no closed form for the state ' + state)


def stress(A, mu):
    div = A[0][0] + A[1][1] + A[2][2]
    tau = [[mu * (A[i][j] + A[j][i]) - (2.0 / 3.0 * mu * div if i == j else 0.0) for j in range(3)] for i in range(3)]
    return tau, math.sqrt(sum(tau[i][j] ** 2 for i in range(3) for j in range(3)))


def viscous(exact, band, pairs, ebounds=None):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    for ns, eu in pairs:
        name = os.path.basename(os.path.normpath(ns))
        reg, geo, state = regions(ns)
        uniform = state in ('linvel', 'linrad')
        A = viscous_field(make_deck, state, (0.0, 0.0, 0.0))[0] if uniform else None
        if ebounds is not None and not uniform:
            raise SystemExit('viscous -e: a uniform stress only (linvel, linrad), not ' + state)
        cn, names = read_tec(os.path.join(ns, 'OUTPUT', 'diagnostic.tec'))
        ce, _ = read_tec(os.path.join(eu, 'OUTPUT', 'diagnostic.tec'))
        ic, n0 = read_tec(os.path.join(ns, 'INPUT', 'ic.tec'))
        s0 = ic[(1, 1, 1, 1)]
        mu = mu_of(ns, s0['p'] / (s0[rho_name(n0)] * RG))
        cons = [n for n in names if n not in ('dt', 'beta')]
        rn = rho_name(cons)
        en = [n for n in cons if n.lower() in ('rhoe', 'rho_e', 'e')]
        mom = [n for n in cons if n != rn and n not in en]
        if not uniform and mom != ['rhou', 'rhov', 'rhow']:
            raise SystemExit('viscous: the momentum of %s is %s, not rhou, rhov, rhow' % (name, mom))
        if uniform:
            tau, tn = stress(A, mu)
            work = sum(tau[i][j] * A[i][j] for i in range(3) for j in range(3))    # tau : grad u, W/m3
        part = {'exact': [], 'band': []}
        eworst = {}
        for kk, vn in cn.items():
            r = reg[kk]
            if r.startswith('G retired') or '(side 0)' in r or '(side 1)' in r:
                continue
            ve = ce[kk]
            f = (0.0, 0.0, 0.0)
            if not uniform:
                Ax, f = viscous_field(make_deck, state, geo[kk]['x'])
                f = [mu * v for v in f]
                tn = stress(Ax, mu)[1]
            e = max(abs(vn[n] / vn['dt'] - ve[n] / ve['dt'] - f[q]) for q, n in enumerate(mom)) * geo[kk]['vu'] / \
                (tn * geo[kk]['h'] ** 2)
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
        convex = numerics_key(ns, 'cut-overlap-fill', 'linear') == 'convex'
        for p, bound in (('exact', exact), ('band', band if convex else exact)):
            e, kk, r = max(part[p])
            verdict(e <= bound, '%s: %s part max |R_v| V / (|tau| h^2) = %.2e (%s, %s) (bound %g)'
                    % (name, p, e, r, kk, bound))
        if ebounds is not None:
            print('  %s: the work of the stress, tau : grad u = %.6e W/m3' % (name, work))
            for key in sorted(eworst):
                e, kk = eworst[key]
                bound = ebounds[1].get(key, ebounds[0]) if convex else ebounds[2].get(key, ebounds[0])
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
            bound = fill_regions.get(key, exact) if numerics_key(ns, 'cut-overlap-fill', 'linear') == 'convex' \
                else exact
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
            bound = fill_regions.get(key, exact) if numerics_key(folder, 'cut-overlap-fill', 'linear') == 'convex' \
                else exact
            verdict(e <= bound, '%s: %s max |rate - exact| V / (F h^2) = %.2e at %s (bound %g)'
                    % (name, key, e, kk, bound))


def mms(bound, folders):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    amp = (0.1, 8.0, 8.0, 8.0, 800.0)
    lev = []
    for folder in folders:
        reg, geo, _ = regions(folder)
        fi, names, fin = finite_field(folder)
        verdict(fin, '%s: the solution is finite' % os.path.basename(os.path.normpath(folder)))
        if not fin:
            return
        rn = rho_name(names)
        acc = {}
        for kk, val in fi.items():
            r = reg[kk].split(' (side')[0]
            if r.startswith('G retired'):
                continue
            ex = make_deck.mms_periodic3d(geo[kk]['x'])
            got = (val[rn], val['u'], val['v'], val['w'], val['p'])
            a = acc.setdefault(r, [0.0, 0.0, 0.0, [0.0] * 5])
            vo = geo[kk]['vo']
            a[0] += vo
            a[1] += geo[kk]['h']
            a[2] += 1
            for q in range(5):
                a[3][q] += abs(got[q] - ex[q]) / amp[q] * vo
        lev.append({r: ([e / a[0] for e in a[3]], a[1] / a[2]) for r, a in acc.items()})
    for r in sorted(lev[-1]):
        for q, name in enumerate(('rho', 'u', 'v', 'w', 'p')):
            es = [l[r][0][q] if r in l else float('nan') for l in lev]
            text = '%-12s %-3s L1 ' % (r, name) + ' '.join('%.3e' % e for e in es)
            orders = []
            for l1, l2 in zip(lev, lev[1:]):
                if r in l1 and r in l2:
                    orders.append(math.log(l1[r][0][q] / l2[r][0][q]) / math.log(l1[r][1] / l2[r][1]))
            text += '  orders ' + ' '.join('%.2f' % o for o in orders)
            verdict(bool(orders) and orders[-1] >= bound, text + ' (bound %g on the finest pair)' % bound)


def mms_errors(folder):
    """per cell of a case of the field periodic3d: (|rho, u, v, w, p - the field| over the amplitudes, open volume,
    region, position)"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    amp = (0.1, 8.0, 8.0, 8.0, 800.0)
    reg, geo, _ = regions(folder)
    fi, names, fin = finite_field(folder)
    verdict(fin, '%s: the solution is finite' % os.path.basename(os.path.normpath(folder)))
    rn = rho_name(names)
    out = {}
    for kk, val in fi.items():
        ex = make_deck.mms_periodic3d(geo[kk]['x'])
        got = (val[rn], val['u'], val['v'], val['w'], val['p'])
        out[kk] = ([abs(got[q] - ex[q]) / amp[q] for q in range(5)], geo[kk]['vo'], reg[kk].split(' (side')[0],
                   geo[kk]['x'], geo[kk]['h'])
    return out


def mms_ratio(cmax, omin, one, pairs):
    layer = ('G band', 'G cut', 'G grouped')
    ones = [mms_errors(f) for f in one]
    for pair in pairs:
        name = os.path.basename(os.path.normpath(pair[0])).rsplit('-r', 1)[0]
        lev, own = [], []
        for f, eo in zip(pair, ones):
            n = round(len(eo) ** (1.0 / 3.0))
            acc, acc_own = {}, {}
            for kk, (err, vo, r, x, h) in mms_errors(f).items():
                if r.startswith('G retired'):
                    continue
                o = acc_own.setdefault(r, [0.0, [0.0] * 5, 0.0, 0])
                o[0] += vo
                o[2] += h
                o[3] += 1
                for q in range(5):
                    o[1][q] += err[q] * vo
                if not r.startswith('G'):
                    continue
                k1 = (1,) + tuple(min(n, max(1, int(x[d] * n) + 1)) for d in range(3))
                a = acc.setdefault('G cut layer' if r in layer else r, [[0.0] * 5, [0.0] * 5, 0.0, 0])
                a[2] += h
                a[3] += 1
                for q in range(5):
                    a[0][q] += err[q] * vo
                    a[1][q] += eo[k1][0][q] * vo
            lev.append(acc)
            own.append(acc_own)
        for key in ('G cut layer', 'G regular'):
            for q, vn in ((1, 'u'), (2, 'v'), (3, 'w')):
                rat = [l[key][0][q] / l[key][1][q] for l in lev]
                hs = [l[key][2] / l[key][3] for l in lev]
                o = math.log(rat[-2] / rat[-1]) / math.log(hs[-2] / hs[-1])
                text = '%s: %s %s, L1 error over the one block\'s in the same cells %s, order of the ratio %+.2f' \
                    % (name, key, vn, ' '.join('%.3f' % x for x in rat), o)
                if key == 'G cut layer':
                    verdict(rat[-1] <= cmax and o >= omin,
                            text + ' (bounds %g at the finest level, %+g)' % (cmax, omin))
                else:
                    print('         not gated: ' + text)
        for r in sorted(own[-1]):
            if not all(r in l for l in own):
                continue
            es = [[l[r][1][q] / l[r][0] for q in range(5)] for l in own]
            hs = [l[r][2] / l[r][3] for l in own]
            o = [math.log(es[-2][q] / es[-1][q]) / math.log(hs[-2] / hs[-1]) for q in range(5)]
            print("         not gated: %s: %s, the pair's own order of the L1 error, the two finest levels: rho %.2f "
                  "u %.2f v %.2f w %.2f p %.2f" % (name, r, o[0], o[1], o[2], o[3], o[4]))


def mms_viscous_divergence(x, mu, k):
    """the divergence of the viscous flux of the field periodic3d at x, mu and k constant: div tau (3), the energy's"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck
    om = 2.0 * math.pi
    sx, cx = math.sin(om * x[0]), math.cos(om * x[0])
    sy, cy = math.sin(om * x[1]), math.cos(om * x[1])
    sz, cz = math.sin(om * x[2]), math.cos(om * x[2])
    u = make_deck.mms_periodic3d(x)[1:4]
    a = 8.0 * om
    G = [[a * cx * sy * cz, a * sx * cy * cz, -a * sx * sy * sz],
         [-a * sx * cy * cz, -a * cx * sy * cz, -a * cx * cy * sz],
         [-a * sx * sy * sz, a * cx * cy * sz, a * cx * sy * cz]]                    # G[i][j] = d u_i / d x_j
    lap = [-3.0 * om * a * sx * sy * cz, -3.0 * om * a * cx * cy * cz, -3.0 * om * a * cx * sy * sz]
    gdiv = [-om * a * sx * sy * cz, om * a * cx * cy * cz, -om * a * cx * sy * sz]   # grad (div u)
    div = G[0][0] + G[1][1] + G[2][2]
    tau = [[mu * (G[i][j] + G[j][i]) - (2.0 / 3.0 * mu * div if i == j else 0.0) for j in range(3)] for i in range(3)]
    dtau = [mu * (lap[i] + gdiv[i] / 3.0) for i in range(3)]

    def temp(y):
        s = make_deck.mms_periodic3d(y)
        return s[4] / (s[0] * RG)

    d = 1.0e-3                                      # the Laplacian of T by fourth-order differences (error ~1e-10)
    lt = 0.0
    for q in range(3):
        f = []
        for m in (-2, -1, 0, 1, 2):
            y = list(x)
            y[q] += m * d
            f.append(temp(y))
        lt += (-f[0] + 16.0 * f[1] - 30.0 * f[2] + 16.0 * f[3] - f[4]) / (12.0 * d * d)
    work = sum(u[i] * dtau[i] for i in range(3)) + sum(tau[i][j] * G[i][j] for i in range(3) for j in range(3))
    return dtau + [work + k * lt]


def mms_truncation(bound, pairs):
    om = 2.0 * math.pi
    layer = ('G band', 'G cut', 'G grouped', 'H layer 1')
    name = os.path.basename(os.path.normpath(pairs[0][0])).rsplit('-r', 1)[0]
    lev = []
    for ns, eu in pairs:
        mu, k = mu_of(ns, 20.0), k_of(ns, 20.0)
        if mu_of(ns, 40.0) != mu or k_of(ns, 40.0) != k:
            raise SystemExit('%s: mms-truncation needs a constant viscosity and conductivity' % ns)
        fm = mu * 8.0 * om
        fe = fm * math.sqrt(40.0 ** 2 + 30.0 ** 2 + 20.0 ** 2) + k * om * 800.0 / RG
        reg, geo, _ = regions(ns)
        cn, names = read_tec(os.path.join(ns, 'OUTPUT', 'diagnostic.tec'))
        ce, _ = read_tec(os.path.join(eu, 'OUTPUT', 'diagnostic.tec'))
        cons = [n for n in names if n not in ('dt', 'beta')]
        rn = rho_name(cons)
        en = [n for n in cons if n.lower() in ('rhoe', 'rho_e', 'e')][0]
        mom = [n for n in cons if n != rn and n != en]
        acc = {}
        for kk, vn in cn.items():
            r = reg[kk].split(' (side')[0]
            if r.startswith('G retired'):
                continue
            ve = ce[kk]
            ex = mms_viscous_divergence(geo[kk]['x'], mu, k)
            w = geo[kk]['vu'] / geo[kk]['h'] ** 2
            em = max(abs(vn[n] / vn['dt'] - ve[n] / ve['dt'] - ex[q]) for q, n in enumerate(mom)) * w / fm
            ee = abs(vn[en] / vn['dt'] - ve[en] / ve['dt'] - ex[3]) * w / fe
            for key in (r, 'cut layer') if r in layer else (r,):
                a = acc.setdefault(key, [0.0, 0.0, 0.0, 0])
                a[0] += em
                a[1] += ee
                a[2] += geo[kk]['h']
                a[3] += 1
        lev.append({key: (a[0] / a[3], a[1] / a[3], a[2] / a[3]) for key, a in acc.items()})
    for key in ['cut layer'] + sorted(r for r in lev[-1] if r != 'cut layer'):
        for q, what in enumerate(('momentum', 'energy')):
            es = [l[key][q] for l in lev]
            orders = [math.log(l1[key][q] / l2[key][q]) / math.log(l1[key][2] / l2[key][2])
                      for l1, l2 in zip(lev, lev[1:])]
            text = '%s: %s, %s mean |R_v - D| V / (F h^2) %s  orders %s' % (
                name, key, what, ' '.join('%.3e' % e for e in es), ' '.join('%.2f' % o for o in orders))
            if key == 'cut layer':
                verdict(bool(orders) and orders[-1] >= bound, text + ' (bound %g on the finest pair)' % bound)
            else:
                print('         not gated: ' + text)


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
    c, L, ax = md.a20_owner(r)
    d = [x[a] - c[a] for a in range(3)]
    loc = [sum(ax[a][b] * d[b] for b in range(3)) for a in range(3)]
    return all(abs(loc[a]) <= L[a] / 2.0 for a in range(3))


def l1(items):
    v = sum(w for _, w in items)
    return sum(e * w for e, w in items) / v if v > 0 else float('nan')


def errors_lm(folder):
    """per cell the errors of rho, of the velocity (|u - u_exact|) and of p against make_deck.py's low-Mach vortex at
    the run's final time, with the open volume"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import make_deck as md
    reg, geo, _ = regions(folder)
    cv, names = read_tec(os.path.join(folder, 'OUTPUT', 'field.tec'))
    rn = rho_name(names)
    t = final_time(folder)
    out = {}
    for k, v in cv.items():
        if reg[k].startswith('G retired'):
            continue
        ex = md.vortex(geo[k]['x'], t, 0.5, 0.5, True, md.VLM)
        du = math.sqrt(sum((v[q] - ex[i + 1]) ** 2 for i, q in enumerate(('u', 'v', 'w'))))
        out[k] = ((abs(v[rn] - ex[0]), du, abs(v['p'] - ex[4])), geo[k]['vo'])
    return reg, geo, out, t, md.VLM * md.US


def orderlm(pair, one, r, bound):
    reg, geo, ep, tp, us = errors_lm(pair)
    _, geo1, e1, t1, _ = errors_lm(one)
    print('  r = %d: final times %.10e (pair), %.10e (one block)' % (r, tp, t1))
    inH = [k for k in e1 if inside_H(geo1[k]['x'], r)]
    for name, f in (('G regular', lambda q: q.startswith('G regular')), ('G band', lambda q: q.startswith('G band')),
                    ('G cut+grouped', lambda q: q.startswith('G cut') or q.startswith('G grouped')),
                    ('H', lambda q: q.startswith('H'))):
        keys = [k for k in ep if f(reg[k])]
        refk = [k for k in keys if k[0] == 1 and k in e1] if name == 'G regular' else inH
        pe = [l1([(ep[k][0][q], ep[k][1]) for k in keys]) for q in range(3)]
        re = [l1([(e1[k][0][q], e1[k][1]) for k in refk]) for q in range(3)]
        text = 'r = %d, %-13s velocity L1 %.4e (%.3e of VLM sqrt(1e5)), one block %.4e, ratio %.3f; ' \
               'rho ratio %.3f, p ratio %.3f' % (r, name, pe[1], pe[1] / us, re[1], pe[1] / re[1], pe[0] / re[0],
                                                pe[2] / re[2])
        if bound is None:
            print('  ' + text)
        else:
            verdict(pe[1] / re[1] <= bound, text + ' (bound %g)' % bound)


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
        if a[1] == '-t':
            freestream(a[3:], float(a[2]))
        else:
            freestream(a[1:])
    elif mode == 'contact':
        if a[1] == '-b':
            contact(a[3:], float(a[2]))
        else:
            contact(a[1:])
    elif mode == 'contact106':
        contact106(float(a[1]), a[2:])
    elif mode == 'late':
        late(a[1:])
    elif mode == 'drift':
        if a[2] == '-m':
            drift(float(a[1]), a[4:], float(a[3]))
        elif a[2] == '-n':
            drift(float(a[1]), a[3:], mass_only=True)
        else:
            drift(float(a[1]), a[2:])
    elif mode == 'drift-vs':
        drift_vs(float(a[1]), a[2], a[3])
    elif mode == 'finite':
        finite(a[1:])
    elif mode == 'merge':
        merge(float(a[1]), a[2:])
    elif mode == 'implicit':
        implicit(float(a[1]), a[2], a[3])
    elif mode == 'ramp':
        ramp(float(a[1]), float(a[2]), a[3], a[4])
    elif mode == 'wallheat':
        wallheat(float(a[1]), region_bounds(float(a[2]), a[3].split(',')), a[4])
    elif mode == 'species':
        if a[1] == '-b':
            species(a[3:], float(a[2]))
        else:
            species(a[1:])
    elif mode == 'wall':
        if a[1] == '-s':
            wall(float(a[2]), a[3], a[4], True)
        else:
            wall(float(a[1]), a[2], a[3])
    elif mode == 'closure':
        sh = a[1] == '-s'
        a = [a[0]] + a[2:] if sh else a
        et = float(a[2]) if a[1] == '-e' else None
        a = [a[0]] + a[3:] if a[1] == '-e' else a
        closure(float(a[1]), a[2], a[3], a[4] if len(a) > 4 else None, et, sh)
    elif mode == 'same':
        same(float(a[1]), a[2], a[3])
    elif mode == 'chemistry':
        chemistry(float(a[1]), float(a[2]), a[3], a[4])
    elif mode == 'onedim':
        onedim(float(a[1]), a[2:])
    elif mode == 'positive':
        positive(a[1:])
    elif mode == 'fronts':
        fronts(float(a[1]), list(zip(a[2::2], a[3::2])))
    elif mode == 'rsum':
        if a[2] == '-m':
            rsum(float(a[1]), a[4:], float(a[3]))
        else:
            rsum(float(a[1]), a[2:])
    elif mode == 'viscous':
        if a[3] == '-e':
            lin = region_bounds(float(a[4]), a[8].split(',')) if a[7] == '-l' else {}
            rest = a[9:] if a[7] == '-l' else a[7:]
            viscous(float(a[1]), float(a[2]), list(zip(rest[0::2], rest[1::2])),
                    (float(a[4]), region_bounds(float(a[5]), a[6].split(',')), lin))
        else:
            viscous(float(a[1]), float(a[2]), list(zip(a[3::2], a[4::2])))
    elif mode == 'viscous-t':
        viscous_t(float(a[1]), float(a[2]), region_bounds(float(a[2]), a[3].split(',')), list(zip(a[4::2], a[5::2])))
    elif mode == 'turbulence':
        turbulence(float(a[1]), float(a[2]), region_bounds(float(a[2]), a[3].split(',')), a[4:])
    elif mode == 'stable':
        stable(a[1:])
    elif mode == 'mixture':
        mixture(float(a[1]), float(a[2]), a[3:])
    elif mode == 'mms':
        mms(float(a[1]), a[2:])
    elif mode == 'mms-ratio':
        mms_ratio(float(a[1]), float(a[2]), a[3].split(','), [p.split(',') for p in a[4:]])
    elif mode == 'mms-truncation':
        mms_truncation(float(a[1]), list(zip(a[2::2], a[3::2])))
    elif mode == 'order':
        order(a[1], a[2], int(a[3]), float(a[4]) if len(a) > 4 else None)
    elif mode == 'orderlm':
        orderlm(a[1], a[2], int(a[3]), float(a[4]) if len(a) > 4 else None)
    else:
        raise SystemExit(__doc__)
    sys.exit(1 if fails else 0)

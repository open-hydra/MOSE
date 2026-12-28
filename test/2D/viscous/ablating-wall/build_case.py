#!/usr/bin/env python3
"""Generate the mesh, initial condition and BC file for the ablating-wall case.

Geometry: a thin vertical column of gas, one-dimensional in y.

      face 4  (j = ny)   outflow
    +-------------------+
    |                   |
    |  gas column       |   faces 1,2 : symmetry -> the solution is 1-D in y
    |                   |
    +-------------------+
      face 3  (j = 1)    ablating wall (BC 503 / 504)

The ablating wall blows gas into the column; it leaves through the outflow at
the top. The column is initialised isothermal at the wall temperature, which
makes the conductive heat flux at the wall vanish, so the surface energy
balance collapses to a closed form that verify.py checks (see the module
docstring there). The gas starts at rest: the velocity field must be generated
by the blowing itself.

Usage:  python3 build_case.py <config>
"""

import os
import sys

from gsi_models import (MELT, PYRO_ID, RUNIV, PyrolysisTable, Thermo, ablator, mdot_melting, mdot_pyrolysis,
                        read_phase, wall_temperature_radiative_equilibrium, write_pyrolysis_table)

# --- discretisation ----------------------------------------------------------
NX, NY = 4, 12
LX, LY = 2.0e-3, 6.0e-3         # [m]
LZ     = 5.0e-4                 # [m] (single cell, 2-D plane)

P0     = 101325.0               # ambient / outflow pressure [Pa]
R_AIR  = 8314.46261815324 / 28.970418    # gas constant of the single-species gas (FLINT Runiv)

# Boundary condition type codes (see src/lib/io/IO_BC.f90)
BC_UNUSED, BC_SYMMETRY, BC_EXTRAPOLATION = 0, 300, 400
BC_MELTING, BC_PYROLYSIS, BC_SRM = 503, 504, 502
BC_REACTIONS, BC_ABLATOR = 505, 506

# Solid propellant grain (BC 502): Saint-Robert's law in mass-flux form,
#   mdot = a * (p/pRef)**n ,  a (the record's mdot_ref) in kg/(m2 s).
# With pRef at the column pressure the reference mass flux is simply a.
# mode 1: a wall that blows the products in; mode 2: an inflow (the mass-flux inlet 404); T_af the total temperature.
SRM = dict(Taf=1500.0, a=0.2, n=0.35)

# --- configurations ----------------------------------------------------------
# Each entry fixes the wall model and the radiative flux driving the ablation.
# 'wall_face' selects which end of the column ablates: 3 is the low-j face,
# 4 the high-j one. The two are the same physical problem mirrored, but they
# exercise opposite branches of the face-orientation bookkeeping in the BC, so
# both are run.
CONFIGS = {
    'melting':     dict(bc=BC_MELTING,   Tw=800.0, qrad=2.0e5, wall_face=3),
    'htpb':        dict(bc=BC_PYROLYSIS, gsi_id=1, qrad=1.0e6, wall_face=3),
    # A fuel loaded with a condensed phase: the binder, 0.9 of its volume, alone pyrolyses (the value after the mass
    # fractions of the 504 line, which the other configurations leave out: an unloaded fuel)
    'htpb-loaded': dict(bc=BC_PYROLYSIS, gsi_id=1, qrad=1.0e6, wall_face=3, binder_vf=0.9),
    'hdpe':        dict(bc=BC_PYROLYSIS, gsi_id=2, qrad=1.0e6, wall_face=3),
    'pp':          dict(bc=BC_PYROLYSIS, gsi_id=3, qrad=1.0e6, wall_face=3),
    'melting-top': dict(bc=BC_MELTING,   Tw=800.0, qrad=2.0e5, wall_face=4),
    'hdpe-top':    dict(bc=BC_PYROLYSIS, gsi_id=2, qrad=1.0e6, wall_face=4),
    # No radiation and a gas colder than the wall: the surface loses heat instead of
    # gaining it, the melting energy balance returns a non-positive mass flux, and
    # the boundary condition must fall back to an impermeable isothermal wall.
    'melting-inert': dict(bc=BC_MELTING, Tw=800.0, qrad=0.0, wall_face=3,
                          T_init=400.0, inert=True),
    # Burning propellant grain. The rate comes from the pressure, not from an
    # energy balance, and the wall sits at the flame temperature; the column is
    # still the same exact solution. This is the case that pins the enthalpy of
    # the injected gas: if the products were injected cold the column could not
    # stay at Taf.
    'srm':         dict(bc=BC_SRM, wall_face=3),
    # A melting wall driven by conduction alone: no radiation, and a column hotter than
    # the wall. The run ends with the wall cell still far above Tw, so the conductive
    # flux the wall reports is large, and verify.py checks the conductivity behind it:
    # the interior's, k = mu cp / Pr with the deck's laminar Prandtl number.
    'melting-conduction': dict(bc=BC_MELTING, Tw=800.0, qrad=0.0, wall_face=3,
                               T_init=1200.0, conduction=True),
    'srm-top':     dict(bc=BC_SRM, wall_face=4),
    # The same grain in its inflow mode: the face is the mass-flux inlet 404 at the total temperature T_af along
    # the normal, with the mass flux of the law. The gas starts at rest, so the inlet must let the products in
    # although the cell does not move them in (an inlet 404 alone closes the face then); on both ends, for the two
    # orientations of the normal.
    'srm-inflow':     dict(bc=BC_SRM, wall_face=3, srm_mode=2),
    'srm-inflow-top': dict(bc=BC_SRM, wall_face=4, srm_mode=2),
    # Surface reactions of a carbon wall (BC 505), on the gas of test/common/CHO-N2-viscous, which run.sh links in
    # gsi/<config>/INPUT: N2 with H2O and CO2 at 1800 K, whose reactions absorb heat (q_rad > 0), on both ends; N2 with
    # O2 at 1500 K, whose reaction releases it (q_rad < 0: the surface loses heat). y0: mass fractions. q_rad is the heat
    # the surface absorbs at the initial state (gsi_initial_state), so that the balance has its root at T0 at the start.
    'carbon':     dict(bc=BC_REACTIONS, T0=1800.0, y0={'N2': 0.8, 'H2O': 0.1, 'CO2': 0.1}, wall_face=3),
    'carbon-top': dict(bc=BC_REACTIONS, T0=1800.0, y0={'N2': 0.8, 'H2O': 0.1, 'CO2': 0.1}, wall_face=4),
    'carbon-o2':  dict(bc=BC_REACTIONS, T0=1500.0, y0={'N2': 0.98, 'O2': 0.02}, wall_face=3),
    # The pyrolysing ablator (BC 506) on the column of 'carbon': with the table of gsi_models.write_pyrolysis_table
    # (phi = 0.25, h_v0 = -8.44e5 J/kg) on both ends; with phi = 0 and h_v0 = 0, which must be 'carbon' byte for byte;
    # with phi = 0 and h_v0 = -8.44e5 J/kg, the control of that comparison. Refused at set-up (run.sh refuse_gsi): no
    # table file, pyro_id beyond the tables of the file, a table with a condensed-carbon column.
    'ablator':        dict(bc=BC_ABLATOR, T0=1800.0, y0={'N2': 0.8, 'H2O': 0.1, 'CO2': 0.1}, phi=0.25, h_v0=-8.44e5,
                           pyro_id=1, wall_face=3),
    'ablator-top':    dict(bc=BC_ABLATOR, T0=1800.0, y0={'N2': 0.8, 'H2O': 0.1, 'CO2': 0.1}, phi=0.25, h_v0=-8.44e5,
                           pyro_id=1, wall_face=4),
    'ablator-phi0':   dict(bc=BC_ABLATOR, T0=1800.0, y0={'N2': 0.8, 'H2O': 0.1, 'CO2': 0.1}, wall_face=3),
    'ablator-hv0':    dict(bc=BC_ABLATOR, T0=1800.0, y0={'N2': 0.8, 'H2O': 0.1, 'CO2': 0.1}, h_v0=-8.44e5, wall_face=3),
    'ablator-nofile': dict(bc=BC_ABLATOR, T0=1800.0, y0={'N2': 0.8, 'H2O': 0.1, 'CO2': 0.1}, phi=0.25, pyro_id=1,
                           table='none', refused=True, wall_face=3),
    'ablator-pyro2':  dict(bc=BC_ABLATOR, T0=1800.0, y0={'N2': 0.8, 'H2O': 0.1, 'CO2': 0.1}, phi=0.25, pyro_id=2,
                           refused=True, wall_face=3),
    'ablator-cond':   dict(bc=BC_ABLATOR, T0=1800.0, y0={'N2': 0.8, 'H2O': 0.1, 'CO2': 0.1}, phi=0.25, pyro_id=1,
                           table='condensed', refused=True, wall_face=3),
}


def expected_wall_state(cfg):
    """Wall temperature and blown mass flux of the isothermal-column solution."""
    if cfg['bc'] == BC_SRM:
        Tw = SRM['Taf']
        mdot = SRM['a']          # pRef is the column pressure, so (p/pRef)**n = 1
    elif cfg['bc'] in (BC_REACTIONS, BC_ABLATOR):
        Tw = cfg['T0']
        mdot = 0.0 if cfg.get('refused') else gsi_initial_state(cfg)[1]
    elif cfg['bc'] == BC_MELTING:
        Tw = cfg['Tw']
        mdot = 0.0 if cfg.get('inert') else mdot_melting(cfg['qrad'], Tw=Tw)
    else:
        model = PYRO_ID[cfg['gsi_id']]
        Tw = wall_temperature_radiative_equilibrium(model, cfg['qrad'], binder_vf=cfg.get('binder_vf', 1.0))
        mdot = mdot_pyrolysis(model, Tw, cfg.get('binder_vf', 1.0))
    return Tw, mdot


def gsi_gas(cfg):
    """The gas of a 505/506 column (INPUT/phase.txt and INPUT/thermo.dat): names, molar masses, h_s(T), the mass
    fractions y0 on the order of names, and their gas constant."""
    names, W = read_phase('INPUT/phase.txt')
    y = [cfg['y0'].get(s, 0.0) for s in names]
    return names, W, Thermo('INPUT/thermo.dat'), y, sum(ys * RUNIV / w for ys, w in zip(y, W))


def gsi_initial_state(cfg):
    """q_rad and mdot of a 505/506 column at its initial state (T0, y0, P0, at rest): q_rad is the heat q(T0) that the
    surface absorbs there, so that T0 is the root of the surface energy balance at the start (q_conv = 0)."""
    names, W, h, y, R = gsi_gas(cfg)
    rho = P0 / (R * cfg['T0'])
    phi = cfg.get('phi', 0.0)
    table = PyrolysisTable('INPUT/pyrolysis.dat', names) if phi > 0.0 else None
    _, mdot, q = ablator([ys * rho for ys in y], cfg['T0'], P0, names, W, h, phi, cfg.get('h_v0', 0.0), table)
    return q, mdot


def write_mesh(path):
    ni, nj, nk = NX + 1, NY + 1, 2
    xs = [LX * i / NX for i in range(ni)]
    ys = [LY * j / NY for j in range(nj)]
    zs = [0.0, LZ]

    x, y, z = [], [], []
    for k in range(nk):
        for j in range(nj):
            for i in range(ni):
                x.append(xs[i]); y.append(ys[j]); z.append(zs[k])

    with open(path, 'w') as f:
        f.write(' VARIABLES ="x" "y" "z"\n')
        f.write(f' ZONE  T = Block1, I={ni}, J={nj}, K={nk}, '
                'DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL)\n')
        for arr in (x, y, z):
            for v in arr:
                f.write(f' {v: .15E}\n')


def write_ic(path, Tw, massf=None, R=R_AIR):
    """Uniform state at rest, isothermal at the wall temperature; massf: the mass fractions of a gas of several species
    (the 505/506 columns) of gas constant R."""
    ni, nj, nk = NX + 1, NY + 1, 2
    ncell = NX * NY * 1
    rho = P0 / (R * Tw)
    massf = [1.0] if massf is None else massf

    xs = [LX * i / NX for i in range(ni)]
    ys = [LY * j / NY for j in range(nj)]
    zs = [0.0, LZ]
    x, y, z = [], [], []
    for k in range(nk):
        for j in range(nj):
            for i in range(ni):
                x.append(xs[i]); y.append(ys[j]); z.append(zs[k])

    with open(path, 'w') as f:
        f.write('VARIABLES = "x" "y" "z" ' + ' '.join(f'"rho{k + 1}"' for k in range(len(massf))) +
                ' "u" "v" "w" "p"\n')
        f.write(f'ZONE T="Block1", I={ni}, J={nj}, K={nk}, DATAPACKING=BLOCK, '
                f'VARLOCATION=([1-3]=NODAL,[4-{7 + len(massf)}]=CELLCENTERED)\n')
        for arr in (x, y, z):
            for v in arr:
                f.write(f' {v: .15E}\n')
        for value in [rho * m for m in massf] + [0.0, 0.0, 0.0, P0]:     # rho1 .. rhoN, u, v, w, p
            for _ in range(ncell):
                f.write(f' {value: .15E}\n')


def write_bc(path, cfg):
    """One record per boundary cell face: 'block i j k face type', plus a
    parameter line for the types that carry data."""
    # Records must be grouped by face and in ascending face order: the solver
    # walks the boundary list with per-face counters, so an out-of-order file
    # silently mis-associates boundary cells with their faces.
    per_face = {f: [] for f in range(1, 7)}

    def rec(face, i, j, k, bctype, params=None):
        per_face[face].append(f'{1:8d}{i:8d}{j:8d}{k:8d}{face:8d}{bctype:8d}')
        if params is not None:
            per_face[face].append(params)

    # faces 1 / 2 : symmetry planes that keep the solution one-dimensional
    for j in range(1, NY + 1):
        rec(1, 1,  j, 1, BC_SYMMETRY)
    for j in range(1, NY + 1):
        rec(2, NX, j, 1, BC_SYMMETRY)

    # the ablating wall, with the outflow at the opposite end of the column
    wall_face = cfg['wall_face']
    wall_j    = 1 if wall_face == 3 else NY
    vent_face = 4 if wall_face == 3 else 3
    vent_j    = NY if wall_face == 3 else 1

    for i in range(1, NX + 1):
        # Full double precision: the verifier checks algebraic identities of the
        # wall model to round-off, which a truncated constant would break.
        if cfg['bc'] == BC_SRM:
            # mdot_ref, n, pRef, Taf, mode, mass fractions(1:nsc) (no turbulence values: a laminar run)
            p = (f"    {SRM['a']:.17E},    {SRM['n']:.17E},    {P0:.17E},"
                 f"    {SRM['Taf']:.17E},    {float(cfg.get('srm_mode', 1)):.17E},"
                 f"    {1.0:.17E},")
        elif cfg['bc'] == BC_MELTING:
            # cp_wall, Tw, Ti_wall, dh_wall, qrad, eps_wall, mass fractions(1:nsc)
            p = (f"    {MELT['cp']:.17E},    {cfg['Tw']:.17E},    {MELT['Ti']:.17E},"
                 f"    {MELT['dh']:.17E},    {cfg['qrad']:.17E},    {0.0:.17E},"
                 f"    {1.0:.17E},")
        elif cfg['bc'] == BC_REACTIONS:
            # surface reaction id (1: Bradley), qrad, eps_wall, as ATLAS writes them (MOSE reads the first two)
            p = f"    {1:d},    {cfg['qrad']:.17E},    {0.0:.17E},"
        elif cfg['bc'] == BC_ABLATOR:
            # pyrolysis-gas table id, surface reaction id (1: Bradley), phi, h_v0, qrad, eps_wall
            p = (f"    {cfg.get('pyro_id', 0):d},    {1:d},    {cfg.get('phi', 0.0):.17E},"
                 f"    {cfg.get('h_v0', 0.0):.17E},    {cfg['qrad']:.17E},    {0.0:.17E},")
        else:
            # pyrolysis model id, qrad, eps_wall, mass fractions(1:nsc), [binder volume fraction]
            p = (f"    {cfg['gsi_id']:d},    {cfg['qrad']:.17E},    {0.0:.17E},"
                 f"    {1.0:.17E},")
            if 'binder_vf' in cfg:
                p += f"    {cfg['binder_vf']:.17E},"
        rec(wall_face, i, wall_j, 1, cfg['bc'], p)

    for i in range(1, NX + 1):
        rec(vent_face, i, vent_j, 1, BC_EXTRAPOLATION)

    # faces 5 / 6 : inactive third direction
    for f in (5, 6):
        for j in range(1, NY + 1):
            for i in range(1, NX + 1):
                rec(f, i, j, 1, BC_UNUSED)

    lines = [ln for f in range(1, 7) for ln in per_face[f]]
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in CONFIGS:
        sys.exit(f'usage: build_case.py [{"|".join(CONFIGS)}]')
    name = sys.argv[1]
    cfg = CONFIGS[name]

    os.makedirs('MESH', exist_ok=True)
    os.makedirs('INPUT', exist_ok=True)
    os.makedirs('OUTPUT', exist_ok=True)

    massf, R_gas = None, R_AIR
    if cfg['bc'] in (BC_REACTIONS, BC_ABLATOR):
        names, W, _, massf, R_gas = gsi_gas(cfg)
        if cfg.get('phi', 0.0) > 0.0 and cfg.get('table') != 'none':
            write_pyrolysis_table('INPUT/pyrolysis.dat', names, W, condensed=cfg.get('table') == 'condensed')
        cfg = dict(cfg, qrad=0.0 if cfg.get('refused') else gsi_initial_state(cfg)[0])
    Tw, mdot = expected_wall_state(cfg)
    T_init = cfg.get('T_init', Tw)

    write_mesh('MESH/mesh.tec')
    write_ic('INPUT/ic.tec', T_init, massf, R_gas)
    write_bc('INPUT/bc.txt', cfg)

    # Record the *configuration* only. verify.py re-derives the reference solution
    # from gsi_models itself, so the check never degenerates into comparing the
    # generator with itself.
    rho = P0 / (R_gas * Tw)
    with open('INPUT/case.txt', 'w') as f:
        f.write(f'config {name}\n')
        f.write(f'bc {cfg["bc"]}\n')
        f.write(f'qrad {cfg.get("qrad", 0.0)!r}\n')
        f.write(f'srm_Taf {SRM["Taf"]!r}\n')
        f.write(f'srm_a {SRM["a"]!r}\n')
        f.write(f'srm_n {SRM["n"]!r}\n')
        f.write(f'srm_mode {cfg.get("srm_mode", 1)}\n')
        f.write(f'gsi_id {cfg.get("gsi_id", 0)}\n')
        f.write(f'binder_vf {cfg.get("binder_vf", 1.0)!r}\n')
        f.write(f'Tw_prescribed {cfg.get("Tw", 0.0)!r}\n')
        f.write(f'wall_face {cfg["wall_face"]}\n')
        f.write(f'T_init {T_init!r}\n')
        f.write(f'inert {int(cfg.get("inert", False))}\n')
        f.write(f'conduction {int(cfg.get("conduction", False))}\n')
        f.write(f'p {P0!r}\n')
        f.write(f'R_gas {R_gas!r}\n')
        f.write(f'T0 {cfg.get("T0", 0.0)!r}\n')
        f.write(f'phi {cfg.get("phi", 0.0)!r}\n')
        f.write(f'h_v0 {cfg.get("h_v0", 0.0)!r}\n')
        f.write('y0 ' + (' '.join(f'{s}={v!r}' for s, v in cfg['y0'].items()) if 'y0' in cfg else 'none') + '\n')

    print(f'{name}: Tw = {Tw:.4f} K, mdot = {mdot:.6f} kg/m2/s, '
          f'v_blow = {mdot / rho:.4f} m/s')


if __name__ == '__main__':
    main()

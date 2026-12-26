#!/usr/bin/env python3
"""Verify the ablating-wall case against its analytic solution.

The case (see build_case.py) is a gas column blown from below by an ablating
wall and vented at the top, initialised isothermal at the wall temperature.
That state is an exact steady solution of the governing equations:

  * the column is isothermal, so the conductive flux at the wall vanishes and
    the surface energy balance reduces to  q_pyro(Tw) = qrad  -- one scalar
    equation whose root is computed here, independently of the solver, by
    bisection (melting instead prescribes Tw, and mdot follows in closed form);
  * with p and T uniform the density is uniform, so continuity makes the
    blowing velocity uniform at  v = mdot / rho  all the way up the column.

The solver is therefore checked against a reference it never sees, on both the
wall quantities it reports and the field it produces.

Exit status: 0 = pass, 1 = fail.
"""

import re
import sys

import numpy as np

from gsi_models import (MELT, PYRO_ID, RUNIV, PyrolysisTable, Thermo, ablator, mdot_melting, mdot_pyrolysis,
                        q_pyrolysis, read_phase, wall_temperature_balance, wall_temperature_radiative_equilibrium)

BC_MELTING, BC_PYROLYSIS, BC_SRM = 503, 504, 502
BC_REACTIONS, BC_ABLATOR = 505, 506

failures = []
checks = 0


def check(what, ok, detail=''):
    global checks
    checks += 1
    status = 'ok  ' if ok else 'FAIL'
    print(f'   [{status}] {what}{("  " + detail) if detail else ""}')
    if not ok:
        failures.append(what)


def close(what, got, want, rtol, unit=''):
    denom = max(abs(got), abs(want))
    rel = abs(got - want) / denom if denom > 0 else 0.0
    check(what, rel <= rtol,
          f'got {got:.8g}{unit}  want {want:.8g}{unit}  rel {rel:.2e} (tol {rtol:g})')


def read_tec(path):
    """Minimal reader for the Tecplot BLOCK files MOSE writes."""
    with open(path) as fh:
        lines = fh.read().split('\n')
    # variable names: quoted ("x" "y") or bare (x y), as ORION writes them since v1.7
    header = lines[0].split('=', 1)[1]
    names = re.findall(r'"([^"]+)"', header) or re.split(r'[\s,]+', header.strip())
    zone = lines[1]
    I, J, K = (int(re.search(rf'{c}=\s*(\d+)', zone).group(1)) for c in 'IJK')
    vals = [float(v) for v in ' '.join(l for l in lines[2:] if not l.startswith('DATASETAUXDATA')).split()]
    n_node = I * J * K
    n_cell = max(I - 1, 1) * max(J - 1, 1) * max(K - 1, 1)
    out, pos = {}, 0
    for idx, name in enumerate(names):
        n = n_node if idx < 3 else n_cell
        out[name] = np.array(vals[pos:pos + n])
        pos += n
    return out, (I, J, K)


def read_case():
    cfg = {}
    for line in open('INPUT/case.txt'):
        key, val = line.split(None, 1)
        cfg[key] = val.strip()
    return cfg


def verify_inert(cfg, wall, field, dims, wall_face, T_init):
    """An inert surface: the flow cannot sustain the ablation, so the boundary
    condition must fall back to an impermeable wall and inject nothing. The
    fallback is the isothermal wall (BC 302's flux), which conducts with the
    interior's conductivity: mu cp / Pr when the deck sets a laminar Prandtl
    number, the transport table's otherwise."""
    I, J, K = dims
    Tw_ref = float(cfg['Tw_prescribed'])

    check('no mass is injected (mdot is exactly zero)',
          np.all(wall['mdot'] == 0.0), f'max |mdot| = {np.max(np.abs(wall["mdot"])):.3e}')
    close('wall held at the prescribed temperature',
          float(np.mean(wall['Tw'])), Tw_ref, 1e-12, ' K')
    check('surface is losing heat to the gas, which is why it cannot melt',
          np.all(wall['qw'] > 0.0), f'qw = {float(np.mean(wall["qw"])):.4g} W/m2 into the gas')

    shape = (max(K - 1, 1), max(J - 1, 1), max(I - 1, 1))
    T = field['T'].reshape(shape)
    v = field['v'].reshape(shape)
    rho = field['rho(1)'].reshape(shape)

    near = 0 if wall_face == 3 else -1
    check('the hot wall conducts heat into the gas',
          float(np.mean(T[:, near, :])) > T_init,
          f'T(wall cell) = {float(np.mean(T[:, near, :])):.2f} K  vs  T_init = {T_init:.2f} K')
    check('gas never exceeds the wall temperature',
          float(np.max(T)) <= Tw_ref * (1.0 + 1e-6), f'max T = {float(np.max(T)):.2f} K')

    # The heat flux the wall reports, against the wall-normal gradient of the state reached. wall.tec gives qw into
    # the gas on every face (Compute_Wall_Properties): the heat into the wall is -qw.
    y = field['y'].reshape((K, J, I))[0, :, 0]
    half = 0.5 * abs(y[1] - y[0]) if wall_face == 3 else 0.5 * abs(y[-1] - y[-2])
    grad = (T[0, near, :] - wall['Tw']) / half
    mu = table_value('INPUT/transport.dat', 1, Tw_ref)
    k_table = table_value('INPUT/transport.dat', 2, Tw_ref)
    cp = table_value('INPUT/thermo.dat', 1, Tw_ref)
    Pr = read_prandtl()
    k_wall = mu * cp / Pr if Pr > 0.0 else k_table
    qw_s = -wall['qw']
    rel = np.abs(qw_s - k_wall * grad) / np.abs(k_wall * grad)
    check('q_w = k dT/dn at every wall face, k the interior conductivity'
          + (f' (mu cp / Pr, Pr = {Pr:g})' if Pr > 0.0 else ' (the table)'),
          float(np.max(rel)) <= 1e-9,
          f'max rel {float(np.max(rel)):.2e} (tol 1e-09); q_w / (k_table dT/dn) = '
          f'{float(np.mean(qw_s / (k_table * grad))):.6f}')

    # Impermeable wall: whatever motion is left is thermal expansion venting, an
    # order of magnitude below the mass flux an ablating surface of this size blows.
    mass_flux = float(np.max(np.abs(rho * v)))
    check('no blowing, only weak expansion-driven flow',
          mass_flux < 5e-2, f'max |rho*v| = {mass_flux:.3e} kg/m2/s')

    print(f'   -> {checks - len(failures)}/{checks} checks passed')
    return 1 if failures else 0


def read_prandtl():
    """[MOSE-Physics] prandtl of the deck; 0 (the default) when it is not set."""
    section = None
    for line in open('input.ini'):
        line = line.split(';')[0].strip()
        if line.startswith('['):
            section = line.strip('[]')
        elif section == 'MOSE-Physics' and '=' in line:
            key, val = (t.strip() for t in line.split('=', 1))
            if key == 'prandtl':
                return float(val)
    return 0.0


def table_value(path, column, T):
    """Single-species MOSE table (thermo.dat, transport.dat): one column at T,
    interpolated linearly between the tabulated temperatures as MOSE does."""
    rows = []
    for line in open(path):
        tok = line.split()
        try:
            rows.append([float(t) for t in tok])
        except ValueError:
            continue
    rows = np.array([r for r in rows if len(r) > column])
    return float(np.interp(T, rows[:, 0], rows[:, column]))


def verify_conduction(cfg, wall, field, dims, wall_face):
    """A melting wall driven by conduction alone (no radiation, a column hotter
    than the wall), caught while the column is still out of equilibrium.

    Whatever state the run reached, the heat flux the wall reports must be the
    conductivity the interior faces use times the wall-normal temperature
    gradient of that state: with a laminar Prandtl number set in the deck,
    k = mu cp / Pr from the wall gas's viscosity and specific heat, not the
    mixture conductivity of the transport table. The column is hot enough that
    the wall keeps melting, so the face is the blowing wall throughout, not the
    impermeable fallback (which has its own conductivity path).
    """
    I, J, K = dims
    Tw_ref = float(cfg['Tw_prescribed'])
    # wall.tec gives qw and mdot into the gas on every face (Compute_Wall_Properties): the heat into the wall is -qw.
    Tw_s, qw_s, md_s = wall['Tw'], -wall['qw'], wall['mdot']

    check('every wall face melts (the blowing wall, not the impermeable fallback)',
          np.all(md_s > 0.0), f'min mdot = {float(np.min(md_s)):+.6g} kg/m2/s')
    close('wall temperature = prescribed value', float(np.mean(Tw_s)), Tw_ref, 1e-12, ' K')

    # The state of the wall-adjacent cells, and their distance from the wall.
    cshape = (max(K - 1, 1), max(J - 1, 1), max(I - 1, 1))
    T = field['T'].reshape(cshape)
    y = field['y'].reshape((K, J, I))[0, :, 0]
    near = 0 if wall_face == 3 else -1
    T_cell = T[0, near, :]
    half = 0.5 * abs(y[1] - y[0]) if wall_face == 3 else 0.5 * abs(y[-1] - y[-2])
    dT = T_cell - Tw_s
    check('the column is still hotter than the wall (a real gradient)',
          np.all(dT > 10.0), f'min T(wall cell) - Tw = {float(np.min(dT)):.4g} K')

    # The two conductivities the wall could use, at the wall temperature.
    Tw = float(np.mean(Tw_s))
    mu = table_value('INPUT/transport.dat', 1, Tw)
    k_table = table_value('INPUT/transport.dat', 2, Tw)
    cp = table_value('INPUT/thermo.dat', 1, Tw)
    Pr = read_prandtl()
    check('the deck sets a laminar Prandtl number', Pr > 0.0, f'prandtl = {Pr:g}')
    if Pr <= 0.0:
        print(f'   -> {checks - len(failures)}/{checks} checks passed')
        return 1
    k_deck = mu * cp / Pr
    sep = abs(k_table - k_deck) / k_deck
    check('mu cp / Pr and the table conductivity differ (so the check can fail)',
          sep > 1e-2, f'k = {k_deck:.6g} vs table {k_table:.6g} W/(m K), {sep:.2e} apart')

    grad = dT / half
    rel = np.abs(qw_s - k_deck * grad) / np.abs(k_deck * grad)
    check('q_w = (mu cp / Pr) dT/dn at every wall face (the interior conductivity)',
          float(np.max(rel)) <= 1e-9,
          f'max rel {float(np.max(rel)):.2e} (tol 1e-09); q_w / (k_table dT/dn) = '
          f'{float(np.mean(qw_s / (k_table * grad))):.6f}')

    absorbed = MELT['dh'] + MELT['cp'] * (Tw - MELT['Ti'])
    close('mdot * heat_absorbed = heat into the wall',
          float(np.mean(md_s)) * absorbed, float(np.mean(qw_s)), 1e-9, ' W/m2')

    print(f'   -> {checks - len(failures)}/{checks} checks passed')
    return 1 if failures else 0


def verify_srm(cfg, field, dims, wall_face):
    """Burning propellant grain (BC 502), in either mode of its record.

    The rate is set by the pressure through Saint-Robert's law rather than by an
    energy balance, and the wall is held at the flame temperature, but the blown
    column is the same exact solution as for the ablative walls. Mode 1 blows the
    products in through a wall; mode 2 lets them in through the mass-flux inlet 404
    at the total temperature T_af: the same column, the same checks (T_af is the total
    temperature in both modes: the column is u^2/(2 cp) = 3e-4 K below it).

    BC 502 is not a viscous wall, so it contributes nothing to OUTPUT/wall.tec and
    everything here is read from the field.  That is the stronger check anyway: the
    column can only stay at Taf if the injected products carry their enthalpy, so
    this case fails loudly if the surface injects cold gas.
    """
    I, J, K = dims
    Taf = float(cfg['srm_Taf'])
    a = float(cfg['srm_a'])
    n = float(cfg['srm_n'])
    p_ref = float(cfg['p'])
    R_gas = float(cfg['R_gas'])

    shape = (max(K - 1, 1), max(J - 1, 1), max(I - 1, 1))
    T = field['T'].reshape(shape)
    v = field['v'].reshape(shape)
    rho = field['rho(1)'].reshape(shape)
    p = field['p'].reshape(shape)

    # Saint-Robert's law evaluated at the pressure the solver actually reached.
    mdot_ref = a * (float(np.mean(p)) / p_ref) ** n

    dT = np.max(np.abs(T - Taf)) / Taf
    check('column stays at the flame temperature',
          dT < 5e-3, f'max |T - Taf| / Taf = {dT:.2e}  (Taf = {Taf:g} K)')

    dp = np.ptp(p) / p_ref
    check('pressure stays uniform', dp < 5e-3, f'spread {dp:.2e}')

    flux = np.abs(rho * v)
    err = np.max(np.abs(flux - mdot_ref)) / mdot_ref
    check('|rho*v| = a (p/pRef)^n through the column',
          err < 5e-3, f'max rel deviation {err:.2e}  (mdot = {mdot_ref:.6g} kg/m2/s)')

    expected_sign = 1.0 if wall_face == 3 else -1.0
    check('blowing is directed away from the grain',
          np.all(np.sign(v) == expected_sign),
          f'mean v = {float(np.mean(v)):+.4g} m/s')

    rho_ref = p_ref / (R_gas * Taf)
    close('blowing speed = mdot / rho', float(np.mean(np.abs(v))),
          mdot_ref / rho_ref, 5e-3, ' m/s')

    print(f'   -> {checks - len(failures)}/{checks} checks passed')
    return 1 if failures else 0


def verify_gsi_reactions(cfg, wall, field, dims, wall_face):
    """Surface reactions of a carbon wall (BC 505) and the pyrolysing ablator (BC 506).

    The reactions consume the oxidisers of the wall cell and their products displace them (the wall gas is the gas of
    the cell), so this column has no steady state: the wall is checked by the exact relations of its model at the state
    the solver reached, as the algebraic checks of the pyrolysing walls in main. With the reported Tw, the wall pressure
    pw (that of the wall cell) and the partial densities of the wall cell, gsi_models evaluates, independently of the
    solver, the rates of GSI_Carbon_Bradley and, with phi > 0, the bilinear lookup of INPUT/pyrolysis.dat at (pw, Tw):
      mdot  = (1 + phi) mdot_ch(Tw)                                     within 1e-11
      q(Tw) = sum_s omega_s h_s(Tw) - mdot h_v0 = q_rad + q_conv         within 1e-11 of the largest of the three
    and solves q(T) = q_rad + q_conv for T, which must be the reported Tw within 1e-11 (this third check restates the
    second as a temperature). OUTPUT/*.tec print 15 significant digits (E23.15 of ORION: up to 5e-15 of each value); a
    rate moves by E/(R Tw) <= 24 times the relative change of Tw (H2O and CO2 at 1500 K) and q by (dq/dT) Tw/q <= 20 times
    (planM probe_configs.out): a floor of at most 1.2e-13, measured at most 6.7e-15 (planM build/m5-ctest.log); 1e-11 keeps
    two decades above it. The balance is the one the solver closed at the reported Tw, with q_conv = k grad T as the wall
    file reports it (computed, not adjusted): a residual left by the 20 secant steps shows here. The closed form of the
    initial state (Tw = T0, the mdot of y0 at P0) is
    printed: the column drifts from it as the oxidisers are consumed (no check)."""
    names, W = read_phase('INPUT/phase.txt')
    h = Thermo('INPUT/thermo.dat')
    phi, h_v0, qrad = float(cfg['phi']), float(cfg['h_v0']), float(cfg['qrad'])
    table = PyrolysisTable('INPUT/pyrolysis.dat', names) if phi > 0.0 else None
    I, J, K = dims
    shape = (max(K - 1, 1), max(J - 1, 1), max(I - 1, 1))
    jw = 0 if wall_face == 3 else -1
    rho_s = [field[f'rho({k + 1})'].reshape(shape)[0, jw, :] for k in range(len(names))]
    err_m = err_q = err_T = 0.0
    for i in range(len(wall['Tw'])):                 # wall record i is the cell i of the wall row (IO_Wall: Is = i)
        Tw, pw, md, qw = float(wall['Tw'][i]), float(wall['pw'][i]), float(wall['mdot'][i]), -float(wall['qw'][i])
        rs = [float(r[i]) for r in rho_s]
        R = sum(r * RUNIV / w for r, w in zip(rs, W)) / sum(rs)
        roi = [r * (pw / (R * Tw)) / sum(rs) for r in rs]          # the wall gas: p and y of the cell, at Tw
        _, m_ref, q_ref = ablator(roi, Tw, pw, names, W, h, phi, h_v0, table)
        err_m = max(err_m, abs(md / m_ref - 1.0))
        err_q = max(err_q, abs(q_ref - (qrad + qw)) / max(abs(q_ref), abs(qrad), abs(qw)))
        f = lambda T: ablator([r * Tw / T for r in roi], T, pw, names, W, h, phi, h_v0, table)[2] - (qrad + qw)
        err_T = max(err_T, abs(wall_temperature_balance(f, Tw, 0.05) / Tw - 1.0))
    check('mdot = the rates of the model at the reported Tw and the wall-cell state' +
          (' (1 + phi) mdot_ch' if phi > 0.0 else ''), err_m <= 1e-11, f'max rel {err_m:.2e} (tol 1e-11)')
    check('q(Tw) = q_rad + q_conv (surface energy balance at the state reached)', err_q <= 1e-11,
          f'max rel {err_q:.2e} (tol 1e-11)')
    check('the root of q(T) = q_rad + q_conv is the reported Tw', err_T <= 1e-11, f'max rel {err_T:.2e} (tol 1e-11)')

    v = field['v'].reshape(shape)
    p = field['p'].reshape(shape)
    expected_sign = 1.0 if wall_face == 3 else -1.0
    check('blowing is directed away from the wall (wall cells)', np.all(np.sign(v[:, jw, :]) == expected_sign),
          f'mean v = {float(np.mean(v[:, jw, :])):+.4g} m/s')
    dp = np.ptp(p) / float(cfg['p'])
    check('pressure stays uniform', dp < 5e-3, f'spread {dp:.2e}')

    # the closed form of the initial state, for the record
    y0 = dict((kv.split('=')[0], float(kv.split('=')[1])) for kv in cfg['y0'].split())
    y = [y0.get(s, 0.0) for s in names]
    T0, P0 = float(cfg['T0']), float(cfg['p'])
    rho0 = P0 / (sum(ys * RUNIV / w for ys, w in zip(y, W)) * T0)
    m0 = ablator([ys * rho0 for ys in y], T0, P0, names, W, h, phi, h_v0, table)[1]
    print(f'   initial state (no check): Tw - T0 = {float(np.mean(wall["Tw"])) - T0:+.4e} K, '
          f'mdot / mdot(T0, y0, p0) - 1 = {float(np.mean(wall["mdot"])) / m0 - 1.0:+.4e}')

    print(f'   -> {checks - len(failures)}/{checks} checks passed')
    return 1 if failures else 0


def main():
    cfg = read_case()
    name = cfg['config']
    bc = int(cfg['bc'])
    qrad = float(cfg['qrad'])
    gsi_id = int(cfg['gsi_id'])
    binder_vf = float(cfg.get('binder_vf', 1.0))   # of a 504 fuel: the pyrolysis law is times it
    p_ref = float(cfg['p'])
    R_gas = float(cfg['R_gas'])
    wall_face = int(cfg['wall_face'])
    T_init = float(cfg['T_init'])
    inert = bool(int(cfg['inert']))
    conduction = bool(int(cfg.get('conduction', '0')))

    mode = f', mode {cfg["srm_mode"]}' if bc == BC_SRM else ''
    print(f'\n== ablating wall: {name} (BC {bc}{mode}, face {wall_face}, '
          f'qrad = {qrad:g} W/m2) ==')

    field, (I, J, K) = read_tec('OUTPUT/field.tec')

    # A burning grain is not a viscous wall, so MOSE writes no wall file for it.
    if bc == BC_SRM:
        check('solution is finite everywhere',
              all(np.all(np.isfinite(v)) for v in field.values()))
        return verify_srm(cfg, field, (I, J, K), wall_face)

    wall, _ = read_tec('OUTPUT/wall.tec')

    # The wall output writes mdot and qw into the gas on every face: mdot as it
    # is (the mass leaves the solid), qw with its sign changed, since the
    # identities below take the heat into the wall.
    Tw_s = wall['Tw']
    qw_s = -wall['qw']
    md_s = wall['mdot']

    # ---- 0. nothing went non-finite -------------------------------------
    finite = all(np.all(np.isfinite(v)) for v in field.values()) and \
             all(np.all(np.isfinite(v)) for v in wall.values())
    check('solution is finite everywhere', finite)

    if inert:
        return verify_inert(cfg, wall, field, (I, J, K), wall_face, T_init)
    if conduction:
        return verify_conduction(cfg, wall, field, (I, J, K), wall_face)

    # ---- 1. the wall state is one-dimensional ---------------------------
    for label, arr in (('Tw', Tw_s), ('mdot', md_s), ('qw', qw_s)):
        spread = np.ptp(arr) / max(abs(np.mean(arr)), 1e-30)
        check(f'{label} uniform along the wall',
              spread < 1e-8, f'spread {spread:.2e}')

    Tw, qw, mdot = float(np.mean(Tw_s)), float(np.mean(qw_s)), float(np.mean(md_s))
    check('blown mass flux is positive (mass leaves the solid)', mdot > 0.0,
          f'mdot = {mdot:+.6g} kg/m2/s')
    if bc in (BC_REACTIONS, BC_ABLATOR):
        return verify_gsi_reactions(cfg, wall, field, (I, J, K), wall_face)

    # ---- 2. analytic reference, derived here and not by the generator ---
    if bc == BC_MELTING:
        Tw_ref = float(cfg['Tw_prescribed'])
        mdot_ref = mdot_melting(qrad, Tw=Tw_ref)
        close('wall temperature = prescribed value', Tw, Tw_ref, 1e-12, ' K')
    else:
        model = PYRO_ID[gsi_id]
        Tw_ref = wall_temperature_radiative_equilibrium(model, qrad, binder_vf=binder_vf)
        mdot_ref = mdot_pyrolysis(model, Tw_ref, binder_vf)
        close('wall temperature = radiative-equilibrium root',
              Tw, Tw_ref, 1e-3, ' K')

    close('blown mass flux = analytic value', mdot, mdot_ref, 1e-3, ' kg/m2/s')

    # ---- 3. exact algebraic relations of the wall model ------------------
    # These hold for the state the solver actually reached, whatever it is, so
    # they test the boundary condition rather than the convergence.
    if bc == BC_MELTING:
        absorbed = MELT['dh'] + MELT['cp'] * (Tw - MELT['Ti'])
        close('mdot * heat_absorbed = heat into the wall',
              mdot * absorbed, qw, 1e-9, ' W/m2')
    else:
        model = PYRO_ID[gsi_id]
        close('mdot = Arrhenius law at the reported Tw',
              mdot, mdot_pyrolysis(model, Tw, binder_vf), 1e-9, ' kg/m2/s')
        # Surface energy balance: with the column isothermal the conductive
        # flux the BC reports is what has to balance the radiative input.
        close('q_pyro(Tw) = qrad + q_conv  (surface energy balance)',
              q_pyrolysis(model, Tw, binder_vf), qrad + qw, 2e-3, ' W/m2')

    # ---- 4. the isothermal column is preserved ---------------------------
    shape = (max(K - 1, 1), max(J - 1, 1), max(I - 1, 1))
    T = field['T'].reshape(shape)
    v = field['v'].reshape(shape)
    rho = field['rho(1)'].reshape(shape)
    p = field['p'].reshape(shape)

    dT = np.max(np.abs(T - Tw)) / Tw
    check('column stays isothermal at the wall temperature',
          dT < 5e-3, f'max |T - Tw| / Tw = {dT:.2e}')

    dp = np.ptp(p) / p_ref
    check('pressure stays uniform', dp < 5e-3, f'spread {dp:.2e}')

    # ---- 5. continuity: the injected mass is what flows along the column ---
    # Every cell counts, the wall-adjacent one included: the boundary condition
    # carries the wall pressure itself, so the blown mass flux is delivered right
    # from the first cell.
    interior = slice(None)
    flux = np.abs((rho * v)[:, interior, :])
    err = np.max(np.abs(flux - mdot)) / mdot
    check('|rho*v| = mdot through the column',
          err < 5e-3, f'max rel deviation {err:.2e}')

    # Mass must leave the wall, i.e. travel away from it: +y off face 3, -y off face 4.
    v_int = v[:, interior, :]
    expected_sign = 1.0 if wall_face == 3 else -1.0
    check('blowing is directed away from the wall',
          np.all(np.sign(v_int) == expected_sign),
          f'mean v = {float(np.mean(v_int)):+.4g} m/s')

    rho_ref = p_ref / (R_gas * Tw)
    close('blowing speed = mdot / rho', float(np.mean(np.abs(v_int))),
          mdot / rho_ref, 5e-3, ' m/s')

    print(f'   -> {checks - len(failures)}/{checks} checks passed')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())

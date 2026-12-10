# Gresho Vortex

The results are discussed in the documentation, [Gresho Vortex](../../../../docs/vv/2D-gresho-vortex.md); this file holds the setup of the case and how to run it.

## Numerical setup

| Parameter | Value |
|---|---|
| Time scheme | RK3 (time-accurate) |
| Final time | $t = 1$ |
| CFL | 0.3 |
| Space reconstruction | MUSCL |
| Flux limiter | minmod |
| Low-Mach cutoff | $M_{co} = 0.005$ ($\approx 5\,M_{\rm peak}$) |
| **Riemann solvers tested** | **AUSM+M** (`input.ini`), **HLLC** (baseline), **LMRoe** |

The cutoff $M_{co}$ is the shared low-Mach dissipation floor described in
[Low-Mach Cutoff Mach](../../../../docs/theory/numerics/riemann/low-mach-cutoff.md).
**HLLC** is the *control*: it carries no low-Mach treatment and shows what the
baseline upwind dissipation does to the vortex. **LMRoe** and **AUSM+M** are the
low-Mach-corrected schemes. HLLC and LMRoe run with `riemann-solver` changed in
`input.ini`.

## How to run

`./MOSE.sh solve <mach>` runs the deck from `INPUT/ic-<mach>.tec`, `<mach>` = 0.1, 0.01 or 0.001. Each
run's `OUTPUT/field.tec` is kept as `OUTPUT/field_<solver>_<n>.tec`, `<n>` = 1, 2, 3 for Mach 0.1, 0.01,
0.001, `<solver>` = `HLLC`, `LMRoe` or `AUSM+M` (the `riemann-solver` of `input.ini`); the cutoff sweep
at Mach 0.001 with LMRoe as `field_LMRoe_3_high.tec` (`riemann-options-Mco = 0.5`) and
`field_LMRoe_3_low.tec` (`riemann-options-Mco = 0.001`). `python3 verify.py` prints the metrics of the
tables of the documentation and writes its three figures (`gresho_mach_matrix.svg`,
`gresho_profiles_by_mach.svg`, `gresho_lmroe_sweep.svg`, kept in `docs/vv/images/`). On one thread a
Mach 0.1 run takes minutes, a Mach 0.001 run hours (about 670 000 time steps).

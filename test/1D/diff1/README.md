# Unity-Lewis Diffusion

The results are discussed in the documentation, [Unity-Lewis Diffusion](../../../docs/vv/1D-diffusion.md); this file holds the setup of the case and how to run it.

## Numerical setup

| Parameter | Value |
|---|---|
| Equations | Navier–Stokes (laminar) |
| Domain | $[0,\,0.05]$ m |
| Grid | $200 \times 1$ |
| Final time | $200$ ms (snapshots every $50$ ms); the test: $10$ ms on 50, 100 and 200 cells |
| Time scheme | RK2 (time-accurate) |
| CFL / VNN | 0.95 / 0.95 |
| Space reconstruction | MUSCL |
| Flux limiter | Van Leer |
| Riemann solver | HLLC |
| Laminar Schmidt $Sc$ | 1.0 |
| Laminar Prandtl $Pr_l$ | 1.0 |

The two ends in $x$ are **periodic** (`201`) and the $j$ faces use symmetry (`300`),
so the only error sources are the diffusive flux and the time integration.

## Test

`./run.sh` (ctest `UnityLewisDiffusion`, tier `medium`) writes the case on 50, 100 and 200 cells in `OUTPUT/n<N>`, runs each to
10 ms with `bin/MOSE` and compares them with the reference. The scripts are those of `test/common/diffusion`, shared
by `diff1` and `diff2`; they run in the folder of the case. Python needs numpy and scipy.

| File of `test/common/diffusion` | Content |
|---|---|
| `reference_lowmach.py` | the reference: spectral low-Mach solver, with the gas tables of `INPUT/` and the closure (`schmidt`, `prandtl`) of `input.ini` |
| `build_case.py` | writes the case on one grid |
| `verify.py` | the comparison and its criteria |
| `plot.py` | the figures and the table of the documentation, from `reference/field1.tec` ... `field4.tec` (MOSE on 200 cells at 50, 100, 150 and 200 ms) |

MOSE with `schmidt = 1.02` against the reference with 1 gives an order of 0.65 for the mass fractions, and with
`prandtl = 1.02` an order of 0.59 for T; the mean pressure is off by 2.7 Pa in both. The test fails for both.

To redo the fields (about 12 minutes at one thread):

```bash
python3 ../../common/diffusion/build_case.py OUTPUT/long 200 0.200 0.050
(cd OUTPUT/long && ../../../../../bin/MOSE)
for i in 1 2 3; do cp OUTPUT/long/OUTPUT/field$i.tec reference/; done
cp OUTPUT/long/OUTPUT/field.tec reference/field4.tec      # 200 ms, the end of the run
python3 ../../common/diffusion/plot.py diffusion
```

# Premixed Laminar Flame

The results are discussed in the documentation, [Premixed Laminar Flame](../../../docs/vv/1D-premixed-flame.md); this file holds the setup of the case and how to run it.

## Numerical setup

| Parameter | Value |
|---|---|
| Equations | Navier–Stokes (laminar) + finite-rate chemistry |
| Mechanism | ZK (25 species) |
| Domain | $[0,\,0.30]$ m |
| Grid | $4000 \times 1$, stretched towards $x = 0.15$ m (45 µm at the flame) |
| Initial condition | the Cantera flame of `reference/`, its $T = 1500$ K point at $x = 0.15$ m |
| Inflow velocity | $S_L$ of the Cantera flame, 0.2832415 m/s |
| Time scheme | RK2 (time-accurate), Strang splitting for chemistry |
| ODE solver | H-rodas (Hairer's RODAS, fourth-order Rosenbrock), tolerances $10^{-8}$ relative for species and temperature, $10^{-12}$ absolute for species, $10^{-6}$ K absolute for temperature |
| CFL | 0.9 |
| End time | 10 ms (231 699 steps of 43 ns) |
| Space reconstruction | MUSCL |
| Flux limiter | Van Albada |
| Riemann solver | HLLC (Batten) |
| Schmidt / Prandtl | 0.7 / 0.7 |

The inflow is a subsonic inlet and the outflow a fixed-pressure outlet; the spanwise faces use symmetry, reducing the problem to 1-D along $i$.

## Reference and initial condition

`reference/cantera_reference.py` computes the Cantera flame (`reference/flame_phi_1.0.csv`): the same mechanism and
thermodynamic data, unity Lewis number, a domain of 0.30 m like MOSE's, and a grid refined until the flame speed is
converged (1726 points; $S_L$ = 0.28529, 0.28426, 0.28355, 0.28324 m/s as the refinement criteria halve). It needs
Cantera 3 (ATLAS's conda environment).

`reference/make_ic.py` writes `INPUT/ic.tec` from it: the template is the initial condition ATLAS ICB builds from the
`[ICB-Block1]` sections of `input.ini` (the unburnt/burnt step), whose cell data the script replaces with the Cantera
flame interpolated at the cell centres.

Starting from the converged flame, the run only has to relax it to MOSE's own discrete flame: the near-flame
structure settles within a few flame times ($\delta_L/S_L \approx 1.6$ ms), the burnt gas downstream as the flow
($u_b \approx 2$ m/s) carries it out. In the reference run, between the solutions at 8 and 9 ms the temperature
against the progress variable changes by less than 0.01 K and the temperature downstream of the front by less than
0.12 K. The flame drifts downstream at 5.6 mm/s (0.06 mm over the run): MOSE's flame speed is 0.278 m/s, 1.9 % below
Cantera's. On cells twice as large it is 0.284 m/s, and the species profiles are 3.4 to 4.7 times further from
Cantera's.

## Run

```bash
cd test/1D/premixed-flame
./MOSE.sh -p 12 solve            # about 4 h on 12 threads (Xeon Gold 6248R)
python3 verify.py                # comparison with Cantera, PASS or FAIL
```

`verify.py` compares the solution with the Cantera flame in a window around the front ($x_f - 5$ mm to $x_f + 3$ cm,
$x_f$ the $T = 1500$ K point of each), with the progress variable taken between the temperatures at the ends of the
window, and writes the figures of the documentation.

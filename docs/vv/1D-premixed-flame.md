# Premixed Laminar Flame

A one-dimensional, freely-propagating **premixed CH$_4$/air laminar flame** at
stoichiometry ($\phi = 1.0$). Unburnt reactants enter at the laminar flame speed
so that the flame is stationary in the computational frame; the case exercises the
**finite-rate chemistry**, **multicomponent transport**, and **compressible
reacting-flow** coupling together, and verifies that MOSE reproduces the flame
structure of an independent low-Mach reference.

Because no analytical solution exists, MOSE is validated against a **Cantera 1-D
freely-propagating flame** solved with the same kinetic mechanism and transport
data. The reference fixes the flame speed, the adiabatic flame temperature, and
the full species structure, so any discrepancy is numerical.

---

## Problem setup

A stoichiometric CH$_4$/air mixture ($Y_{\mathrm{CH_4}} = 0.0552$,
$Y_{\mathrm{O_2}} = 0.2201$, $Y_{\mathrm{N_2}} = 0.7247$) enters at $T_u = 300$ K
and $p = 101325$ Pa. The inflow velocity is set to the laminar flame speed of
the Cantera flame, $u_n = S_L = 0.2832$ m/s, anchoring the flame in the domain.

The Cantera flame is solved on a domain as long as MOSE's (0.30 m), with its grid
refined until the flame speed no longer moves (1726 points; 0.2853, 0.2843, 0.2836,
0.2832 m/s as the refinement criteria halve). The run starts from it, interpolated
on the MOSE grid with its $T = 1500$ K point at $x = 0.15$ m, and lasts 10 ms, about
six flame times: between the solutions at 8 and 9 ms the temperature against the
progress variable changes by less than 0.01 K and downstream of the front by less
than 0.12 K.

ZK mechanism (25 species), 4000 cells over 0.30 m. **Scheme**: HLLC (Batten), MUSCL with the Van Albada limiter.

## Results and verification

### Density and temperature

Density (left axis) and temperature (right axis) against the progress variable
$c = (T - T_u)/(T_b - T_u)$, which aligns the two flames without any spatial
shift. Both solutions are cut to the same window, 5 mm upstream to 3 cm downstream
of their $T = 1500$ K point, and $T_u$, $T_b$ are the temperatures at its ends:
downstream of the flame the temperature keeps rising for tens of centimetres
(radical recombination: 2154 K at 3 cm, 2170 K at 15 cm, 2230 K at equilibrium), so
the largest temperature of each domain would compare two different distances from
the flame. Solid lines are MOSE; open symbols are Cantera.

<figure>
  --8<-- "docs/vv/images/flame-thermo.svg"
</figure>

### Species structure

Major species ($Y_{\mathrm{CH_4}}, Y_{\mathrm{O_2}}, Y_{\mathrm{CO_2}},
Y_{\mathrm{H_2O}}$, left axis) and minor species ($Y_{\mathrm{OH}},
Y_{\mathrm{CO}}$, right axis) against $c$.

<figure>
  --8<-- "docs/vv/images/flame-species.svg"
</figure>

In the window, against $c$ (`verify.py`, which checks each row against its tolerance):

| Quantity | MOSE − Cantera | Tolerance |
|---|---:|---:|
| Temperature | 0.27 K | 0.1 % of $T_b$ |
| $T$ at the end of the window (2154.25 K) | +0.27 K | 0.1 % |
| CH$_4$, O$_2$, CO$_2$, H$_2$O | 0.10 – 0.33 % of their peaks | 1 % |
| CO, OH | 1.3 %, 2.5 % of their peaks | 5 % |
| OH peak ($5.167\times10^{-3}$) | −0.03 % | 3 % |
| CO peak ($3.878\times10^{-2}$) | within 1 % | 3 % |

The CO peak is the largest value over the cells: as the front moves by a cell its
value changes by up to 1 %, the peak being sharp on 45 µm cells. On cells twice as
large (90 µm) the species differences are 3.4 to 4.7 times larger (OH 11.7 %), as a
second-order scheme gives.

**Flame speed.** MOSE's flame drifts downstream at 5.6 mm/s (0.06 mm over the run),
the mean inflow velocity being that of the inlet: its flame speed is 0.278 m/s,
1.9 % below Cantera's 0.2832 m/s (on the 90 µm cells MOSE's is 0.284 m/s). Part of it is the constant
Prandtl number of 0.7: that of the Cantera mixture is 0.67 to 0.72 across the flame.

!!! focus "Partially non-reflective boundaries"
    This case uses **partially non-reflective** inlet and outlet
    conditions, controlled by the reflection factor `rf`: the inflow runs at `rf = 0.5` and the outflow at `rf = 0.001` (nearly fully draining). The `rf` relaxes the characteristic entering the domain toward the imposed target, so outgoing acoustic waves leave instead of reflecting. This keeps the flame anchored and the burnt-gas field clean; a residual low-amplitude ripple remains and averages out, with the mean velocity following the Cantera profile.

"""Cantera reference of the premixed CH4/air flame: phi = 1, 300 K, 1 atm, ZK mechanism, unity Lewis number.

The free flame is solved on a domain of 0.30 m, as long as MOSE's, so that the burnt gas downstream of the flame has
the same extent in both, with the grid refined until the flame speed no longer moves (ratio 2, slope and curve down
to 0.005; 1726 points) and tight tolerances (relative 1e-8, absolute 1e-14). The flame speed of each refinement is
printed: 0.28529, 0.28426, 0.28355, 0.28324 m/s for slope = curve = 0.05, 0.02, 0.01, 0.005.

Writes, next to this script:
  flame_phi_1.0.csv   x, T, u, rho, p and the mass fraction of every species (Y_<name>)
  flame_phi_1.0.txt   S_L, the unburnt density, the T = 1500 K point, the temperature downstream of it

Needs Cantera 3 (the conda environment of ATLAS, ct-env.yaml). Usage: python cantera_reference.py
"""
from pathlib import Path

import cantera as ct
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
MECH = str(HERE.parent / "ZK.yaml")

gas = ct.Solution(MECH)
gas.set_equivalence_ratio(1.0, fuel="CH4", oxidizer="O2:1.0,N2:3.76")
gas.TP = 300.0, ct.one_atm
rho_u = gas.density

f = ct.FreeFlame(gas, width=0.30)
f.transport_model = "unity-Lewis-number"
f.set_max_grid_points(f.flame, 20000)
f.flame.set_steady_tolerances(default=[1e-8, 1e-14])
f.flame.set_transient_tolerances(default=[1e-8, 1e-14])
for slope in (0.05, 0.02, 0.01, 0.005):
    f.set_refine_criteria(ratio=2, slope=slope, curve=slope, prune=0.0)
    f.solve(loglevel=0, refine_grid=True, auto=(slope == 0.05))
    print(f"slope = curve = {slope}: {f.flame.n_points} points, S_L = {f.velocity[0]:.6f} m/s", flush=True)

T = f.T
i = np.argmax(T >= 1500.0)
xf = np.interp(1500.0, T[i - 1:i + 1], f.grid[i - 1:i + 1])
data = {"x": f.grid, "T": T, "u": f.velocity, "rho": f.density, "p": np.full_like(T, f.P)}
for k, sp in enumerate(gas.species_names):
    data[f"Y_{sp}"] = f.Y[k]
pd.DataFrame(data).to_csv(HERE / "flame_phi_1.0.csv", index=False)

eq = ct.Solution(MECH)
eq.set_equivalence_ratio(1.0, fuel="CH4", oxidizer="O2:1.0,N2:3.76")
eq.TP = 300.0, ct.one_atm
eq.equilibrate("HP")
with open(HERE / "flame_phi_1.0.txt", "w") as fh:
    fh.write(f"S_L = {f.velocity[0]:.8f} m/s\nrho_u = {rho_u:.10f} kg/m3\nx_flame(T=1500 K) = {xf:.8f} m\n"
             f"points = {f.flame.n_points}\nT_max = {T.max():.3f} K\nT_ad (HP equilibrium) = {eq.T:.3f} K\n")
    for d in [0.01, 0.02, 0.03, 0.05, 0.10, 0.15]:
        if xf + d <= f.grid[-1]:
            fh.write(f"T(x_flame + {d*100:g} cm) = {np.interp(xf + d, f.grid, T):.3f} K\n")
print((HERE / "flame_phi_1.0.txt").read_text())

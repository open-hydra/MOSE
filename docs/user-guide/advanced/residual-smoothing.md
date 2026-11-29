# Residual smoothing

Implicit residual smoothing (IRS) accelerates steady convergence.

| Key | Default | Meaning | During the run |
|---|---|---|---|
| `irs` | `.false.` | Switch IRS on | taken |
| `irs-beta` | 0.0 | Smoothing coefficient; above 0 also switches IRS on | taken |
| `irs-variables` | `flow` | Residuals smoothed: `flow` (species, momentum, energy) or `all` (also the RANS, soot and passive-scalar equations; for Spalart–Allmaras: the k–ω models diverge with `all`) | taken |

- IRS is on with `irs = true` or `irs-beta` > 0. MOSE refuses it at set-up in a time-accurate run.
- Its arrays are allocated at the start only: a reading of `input.ini` that switches it on in a run started without it is an error of the reading.
- On a run started with it, `irs-beta` and `irs-variables` can change during the run. It goes off when the values in force give neither `irs = true` nor `irs-beta` > 0: `irs-beta = 0` switches it off unless `irs = true` is in force, and `irs = false` leaves it on while `irs-beta` > 0.

# Low-Mach preconditioning

Weiss–Smith preconditioning is for steady, low-Mach flow. It needs `integration-variables = prec` **and** `riemann-solver = HLLC-PC`.

| Key | Default | Meaning |
|---|---|---|
| `preconditioning-Uref` | 0.0 | Uniform $U_r$ [m/s], $a$ where the flow speed exceeds it, no viscous floor; 0: not used |
| `preconditioning-Mach` | 0.0 | $U_r$ that gives this preconditioned Mach number, $a$ where the flow is faster; 0: not used |
| `preconditioning-eps-min` | 0.05 | Floor of $U_r$ as a fraction of the speed of sound $a$. Take it about a tenth of the Mach number of the flow |
| `preconditioning-Ur-min` | 0.0 | Floor on $U_r$ [m/s], in every mode |
| `preconditioning-Ur-factor` | 1.0 | $U_r$ = factor × the flow speed in the default (Weiss–Smith) mode |
| `preconditioning-Ur-smooth` | 0 | Passes of max-smoothing of $U_r$ over the face neighbours |

All are *taken* during the run.

- The modes of $U_r$ take, in this order: `preconditioning-Uref` > 0, then `preconditioning-Mach` > 0, then neither (Weiss–Smith). See [Time Integration](../../theory/numerics/time/preconditioning.md#reference-velocity-of-the-preconditioning).
- `integration-variables = prec` is for steady runs: a time-accurate run with it stops at set-up.
- `HLLC-PC` needs `prec`, and stops at set-up without it. `prec` with another flux keeps a dissipation scaled with the speed of sound: with `HLLC` the low-Mach cylinder at Mach 0.01 diverges.

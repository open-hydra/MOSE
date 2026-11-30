# Equations

`equations` is the first physics choice: `euler` (inviscid) or `navier-stokes` (viscous). It is required, and fixed for the run.

The models layered on the equations, [turbulence](turbulence.md), [chemistry](chemistry.md) and the [rotating frame](rotating-frame.md), are chosen in the same section, `[MOSE-Physics]`, and all follow one pattern: **choose the model in `[MOSE-Physics]`, tune it in its own section, and supply any files it needs in `INPUT/`.** All of these choices are fixed for the run.

A viscous run also needs the transport table of the mixture ([Phase and thermodynamic data](../phase.md)).

| Key | Default | Meaning | During the run |
|---|---|---|---|
| `equations` | required | `euler` or `navier-stokes` | fixed |
| `schmidt` | 0.0 | Laminar Schmidt number | taken |
| `prandtl` | 0.0 | Laminar Prandtl number | taken |

A viscous run with more than one species and `schmidt = 0` needs `INPUT/diffusion.dat`, the table of binary diffusion coefficients, written by the preprocessor with the thermodynamic and transport tables ([Thermodynamics](../../theory/physics/thermo/index.md)). Without it, `schmidt = 0` is an error, at the start and at every reading.

# Turbulence

Turbulence is modelled with Reynolds-averaged (RANS) models, selected with `turbulence` in `[MOSE-Physics]`:

```ini
[MOSE-Physics]
equations = navier-stokes
turbulence = SST
```

| Family | Values of `turbulence` |
|---|---|
| none (default) | `none` |
| Spalart–Allmaras | `SA`, `SA-R`, `SA-RC`, `SAcomp` |
| k–ω | `SST`, `SST-RC`, `Wilcox2006` |
| Reynolds stress (SSG/LRR) | `SSGLRR`, `SSGLRR-SD`, `SSGLRR-w2019`, `SSGLRR-w2019-SD` |

`SSGLRR` is the `SSGLRR-RSM-w2012` model of the [Theory Guide](../../theory/physics/turbulence/ssg-lrr.md); the `-SD`, `-w2019` and `-w2019-SD` variants follow it. The variants ending in `-RC` add a correction meant for steady flows ([variants](../../theory/physics/turbulence/sst-variants.md)).

The options of the models are in `[MOSE-Turbulence]`:

| Key | Default | Meaning |
|---|---|---|
| `Prt` | 0.85 | Turbulent Prandtl number |
| `Sct` | 0.90 | Turbulent Schmidt number |
| `point-implicit` | `.true.` | Point-implicit factor 1/(1 + dt d) on the increment of the turbulence equations. Steady runs only. |
| `omega-wall-bc` | `practical` | Wall value of ω: `practical` (Menter, 60 ν/(β₁ y²)) or `asymptotic` (6 ν/(β y²), for wall-resolved meshes) |
| `sst-production` | `incompressible` | SST production term: `incompressible` (μₜ S²) or `compressible` (τᵢⱼ ∂uᵢ/∂xⱼ, as OpenFOAM kOmegaSST) |
| `sst-dilatation-dissipation` | `none` | Compressibility correction of the SST dissipation (Rumsey 2009): `none`, `wilcox` (free shear layers) or `zeman` (boundary layers) |
| `k-energy-coupling` | `.false.` | Two-equation models: k in the total energy and in the stress tensor (full NASA TMR form). `.false.` gives the TMR m/e variants. SSG/LRR is always in this form. |

`Prt` and `Sct` are *taken* during the run; the others are *fixed*.

## Rules and interactions

- In time-accurate runs `point-implicit` is ignored. When `input.ini` sets `point-implicit = .true.` there, a warning at start-up recalls it.
- Time-accurate runs with `SA-RC` or `SST-RC` print a warning: the correction is for steady flows.
- In time-accurate RANS runs, the stiffness of the turbulence sources limits the time step with no parameter of its own, and SST or Wilcox 2006 may need a CFL ramp at the start. See [Time step](../advanced/time-step.md).
- Multigrid FAS cycle: `cycle-turbulence` puts the RANS equations on the coarse levels. It is not allowed with the SSG/LRR models. See [Multigrid](../advanced/multigrid.md#fas-cycle).
- Multirate stepping supports only `SA`, `SA-R` and `SST` (and `SA-RC`, `SST-RC` with `max-level = 0`). See [Multirate scope](../advanced/multirate.md#scope).
- A cut-overlap mesh (boundary codes `105`, `106`) runs only `SA` among the models. See [Cut-overlap](../boundaries/connections.md#cut-overlap-105-106).
- The theory and numerics of the models are in [Turbulence](../../theory/physics/turbulence/index.md) and [Turbulence numerics](../../theory/physics/turbulence/wall-quantities.md).

# Multigrid

MOSE supports **geometric multigrid** with a $2\!:\!1$ coarsening ratio
in each spatial direction, to start the fine-grid iterations from a
coarse-grid solution.

| Page | What it covers |
|---|---|
| This page | The hierarchy of grids, the level schedule and the level sequence |
| [Restriction and Prolongation](transfer.md) | How a solution and a residual pass between levels |
| [The FAS Cycle](fas-cycle.md) | The V and W cycles of the Full Approximation Scheme |

The input keys are in [Multigrid and FAS](../../../../user-guide/advanced/multigrid.md).

## Grid hierarchy

- **Number of levels**: MGL.
- **Coarsening rule**: each coarse cell corresponds to $2^d$ fine cells
  ($d$ = number of active spatial dimensions).
- **Compatibility**: the fine-grid dimensions must be divisible by
  $2^{\text{MGL}-1}$ in each active direction.

!!! warning "Dimensionality and axis convention"
    Multigrid works for **3-D, 2-D and 1-D** grids, but the reduced-dimension
    cases must use a fixed axis layout, because only the trailing index
    directions are treated as collapsible (a dimension equal to $1$ is held
    fixed and not coarsened):

    | Case | Active directions | Must be singleton ($=1$) |
    |------|-------------------|--------------------------|
    | 3-D  | $i,\,j,\,k$        | —                        |
    | 2-D  | $i,\,j$ (the $i\!-\!j$ plane) | $k$            |
    | 1-D  | $i$               | $j$ **and** $k$          |

    In other words, a **1-D** case must be laid out **along $i$** ($n_j = n_k = 1$),
    and a **2-D** case must lie in the **$i\!-\!j$ plane** ($n_k = 1$). A mesh
    whose non-trivial extent is on $j$ or $k$ alone is *not* supported and will
    coarsen incorrectly.

!!! warning "Starting-mesh divisibility requirement"
    The supplied (finest) mesh must already satisfy the coarsening requirement:
    **every active direction must be divisible by $2^{\text{MGL}-1}$**, while
    singleton directions ($=1$) are exempt. For example, with MGL = 5
    ($2^{4} = 16$) a 1-D mesh needs $n_i$ a multiple of $16$ (e.g. $n_i = 4000$,
    $n_j = n_k = 1$). If this is not met, grid generation / setup will reject the
    mesh. Choose $n_i$ (and $n_j$ in 2-D) accordingly **before** generating the
    grid — the hierarchy is built from this mesh, not the other way around.

## Level schedule

The levels run in sequence, coarsest first: level $n$ runs a given number of
iterations (or until the residual or time criterion of the run, which act on
every level), then its solution is prolongated onto level $n-1$. The output of
the coarse levels, prolongated to the finest grid, is described in the
[User Guide](../../../../user-guide/configure/output.md).

## Level sequence

MOSE runs the levels once each, from the coarsest to the finest (grid
sequencing). At set-up the initial solution is restricted to the coarse
levels; each coarse level runs its own number of iterations, and its
solution is prolongated to the next finer level, down to level 1. The
residual criterion of a steady run and the final time also end a level. The
iteration count starts again from zero on each level, and each level advances
its own time from the initial time of the run (zero in a new run). With
`cycle = none`, the default, there are no V or W cycles, no coarse-grid
correction and no dual time stepping: the coarse levels only provide the
starting solution of the finer ones. With `cycle = v` or `w` the levels below
the one being computed form a multigrid cycle ([The FAS Cycle](fas-cycle.md)).

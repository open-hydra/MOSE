# Multirate: Levels and Macro Step

The integrator has variants, which the pages of this section name.  The level map is
either rebuilt from the local steps every $k$ macro steps (a *recomputed map*,
for production runs) or built at the first macro step and kept (a *fixed
map*, for studies of the order).  The macro step is either adaptive or a
*fixed macro step*, a given multiple of the smallest local step of the first
macro step, for verification.  Condition (4) of the
[non-local CFL condition](nonlocal-cfl.md) is either imposed, by
rejecting and redoing the macro steps that violate it (the *redo*, the
default), only counted, or not checked; the *interface margin* comes with the
redo and can also be applied alone. The input keys of these choices are in
the [User Guide](../../../../user-guide/advanced/multirate.md).

Each cell $c$ gets a **level** $\ell_c \in \{0,\dots,L\}$ and advances with
sub-steps $h_\ell = H/2^{\ell}$, where $H$ is the **macro step** and $L$ the
depth of the map, its deepest level.  The level
comes from the admissible local step $\Delta t^{\text{cap}}_c$ of the cell (the
[local time step](../time-step.md#local-time-step)) and a safety factor $\sigma \ge 1$
(2 by default, see [Non-local CFL condition](nonlocal-cfl.md)), with $L_{\max}$ the deepest level
allowed, for the step $H$ for which the map is built:

$$
\ell_c = \min\Bigl(L_{\max},\ \max\bigl(0,\ \bigl\lceil \log_2(\sigma H/\Delta t^{\text{cap}}_c) - 10^{-12} \bigr\rceil\bigr)\Bigr),
$$

then two rules are imposed, iterated until nothing changes:

- **nesting**: the levels of two cells sharing a face differ by at most one;
- **equal levels across block connections** (direct and periodic): the two
  sides of a connection always advance together, so a connection is never a
  face between levels: its one flux per stage, which the record that owns the
  face computes for both cells, needs the two sides at the same stage times
  ([Blocks and boundary conditions](implementation.md#blocks-and-boundary-conditions)), the
  correction stays within a process, and such a map is nested, so Appendix A
  holds for it.  SeisSol keeps the elements of a dynamic rupture face in one time
  cluster in the same way [18].

The macro step is then

$$
H = \min\Bigl(H_{\text{target}},\ \min_c \Delta t^{\text{cap}}_c\,2^{\ell_c}/\sigma\Bigr),
$$

so every cell advances with $h_{\ell_c} \le \Delta t^{\text{cap}}_c/\sigma$.  The
$10^{-12}$ in the levels, about 4500 units in the last place of a double, keeps a cell at the
limit of a level from being pushed one level finer by the rounding of
$\sigma H/\Delta t^{\text{cap}}_c$ and of its logarithm, which stays below $10^{-13}$; the other comparisons
of steps of the integrator use the same tolerance, as Castro does on the landing of its sub-steps [16].

**Local steps.**  The levels, the depth of the map and $H$ come from the
admissible local steps, so each of them must be a positive finite number.  At
the start of every macro step, in every variant, a cell
whose $\Delta t^{\text{cap}}_c$ is zero, negative, infinite or not a number stops
the run before the map is built: a negative step would make $H$ negative, and
the halving of $H$ while it exceeds a negative $H_{\text{cap}}$ in the redo of
[Non-local CFL condition](nonlocal-cfl.md) would never end; a step
that is not a number can make $H$ not a number, which the floor of the redo
never stops.

Such a step comes from a state that is not physical: a
pressure and a density of opposite signs make the temperature $p/(\rho R)$
negative and the speed of sound not a number; a density and a pressure both
negative make the diffusivity $\mu/\rho$ of a viscous run negative, and the
step negative where the diffusion rate outweighs the convective one; a negative
eddy viscosity can do the same where it makes the diffusivity of every equation
negative and the diffusion rate outweighs the convective rate and the bound of
the stiffness of the turbulence sources; a zero pressure at rest makes the step
of an inviscid run infinite, and a density so small that the diffusion rate
overflows makes the step zero.

A state that is not physical can also give a
positive finite step (a density and a pressure both negative in an inviscid
run): the check does not see it, and the run meets it at the first stage, in
the checks of the faces and of the cells.

**Depth of the map.**  The map of the adaptive step is built for
$H_{\hat L} = 2^{\hat L}\,\Delta t_{\min}/\sigma$ (at most $H_{\text{target}}$), with
$\Delta t_{\min} = \min_c \Delta t^{\text{cap}}_c$ and $\hat L$ the largest depth up to
$L_{\max}$ at which the cell with the largest admissible step,
$\Delta t^{\text{cap}}_{\max}$, keeps level 0 in the rule above (its own term,
without the interface margin below).  The test is monotone in $\hat L$ and holds for
$\hat L = 0$, so $\hat L$ is found from $L_{\max}$ down; without a target
$\hat L = \min(L_{\max}, \lfloor K + 10^{-12} \rfloor)$, with
$K = \log_2(\Delta t^{\text{cap}}_{\max}/\Delta t_{\min})$ the octaves spanned by
the local steps.

The cell with $\Delta t^{\text{cap}}_{\max}$ has level 0, so
$H_{\hat L} \le \Delta t^{\text{cap}}_{\max}/\sigma$ (to $10^{-12}$), and $H \le H_{\hat L}$: the
target bounds $H$ when it sets $H_{\hat L}$, otherwise the cell with $\Delta t_{\min}$
has level $\hat L$, which nesting and the connections do not raise, nor the margin while
$\kappa \le \sigma$ (the default $\sigma = 2$ with cfl $\le 1$), and
its term in $H$ is $H_{\hat L}$, so the depth of the map is $L = \hat L$.

The macro step
therefore does not exceed the admissible step of the slowest cells divided by
$\sigma$, and the rule leaves no coarse level empty; with $\kappa > \sigma$ the margin can raise that cell, and a coarse
level can stay empty.  Nesting, the margin and
the connections only raise levels, so in a strongly stretched mesh they can
raise every cell of the slowest octave as well; the run shows it as a first count
0 in its count of cells per level.

With a target at or below
$\Delta t^{\text{cap}}_{\max}/\sigma$ every depth passes the test and
$\hat L = L_{\max}$: the target already keeps $H$ within the step of the slowest
cells, and the map is the one built for $\min(2^{L_{\max}}\Delta t_{\min}/\sigma,
H_{\text{target}})$, whose depth $L$ is the one the target gives, at most $L_{\max}$.
On a uniform mesh ($K < 1$) the map has one level and $H =
\Delta t_{\min}/\sigma$.  The depth is that of the map of the adaptive step, also
the one that a fixed map keeps; where $H$ is given, with a fixed macro step
and a recomputed map and in the redo, which keeps
the $H$ of its attempt, the levels follow the cells up to $L_{\max}$: for a given
$H > 2^{\lfloor K\rfloor}\Delta t_{\min}/\sigma$ a cut at $\lfloor K \rfloor$
would take the cells with $\Delta t_{\min}$ beyond their limit. The depth
depends only on the state, as the map, and the largest admissible step is that
of all the MPI processes.

The default $L_{\max} = 10$ is a choice, not a bound of the scheme.  The ideal gain, the cell updates of the single-rate
step over those of the multirate step in the same simulated time, does not fall as the depth grows and stops growing at
$\lfloor K \rfloor$, while every level adds its stages, with their exchanges and synchronisations between the processes,
also when it holds few cells; and with $L_{\max}$ above 10 the floor of the redo is not within the step of a
single-rate run ([Non-local CFL condition](nonlocal-cfl.md)). Which depth costs least depends on how many
cells lie in each octave of the local steps and on the cost of a stage.

The map is computed at the first macro step and kept (fixed map) or
recomputed every $k$ macro steps (recomputed map), at the
iterations $1, 1 + k, \dots$ of the run counter.  With the redo a
rejected macro step rebuilds the map with levels that only rise
([Non-local CFL condition](nonlocal-cfl.md)); with $k > 1$ the raised
map stays in use until the next rebuild.  One iteration of
MOSE is one macro step.

**Which map for which run.**  For a fixed map the macro step is a one-step
method of order 2 in time: halving $H$ halves every $h_{\ell_c}$ and the error
drops by four.  If instead the map is rebuilt for each $H$, with every cell at
the coarsest level within its limit, halving $H$ lowers by one the level of
every cell finer than level 0, since every ratio that sets a level
($\sigma H/\Delta t^{\text{cap}}_c$, and $\kappa H/\Delta t^{\text{cap}}_v$ with
the interface margin) is proportional to $H$, so its step $h_{\ell_c}$ stays
the same: its error does not drop, and the measured order would be that of the
change of map, not of the scheme.

A study of the temporal order therefore uses
a fixed map: the map of the adaptive step of the first macro step, kept, also with
a fixed macro step.  A production run needs the opposite: as the state changes,
the map for the $H$ actually taken keeps every cell within its limit at the
coarsest admissible level, while a map kept from another $H$ either wastes
steps or exceeds the limits; so a recomputed map is built for the
$H$ taken, also with a fixed macro step.

A fixed map keeps
every cell within its limit only up to its own step, and it never rises: with an $H$
above that step the finest cells start the first macro step beyond $\Delta t^{\text{cap}}/\sigma$, and every later one
until their admissible step grows by the ratio of $H$ to the step of the map; the run reports it, as
with a recomputed map where $L_{\max}$ levels are not enough.

The macro step lands exactly on the output instants $t_k = k\,\Delta t_{out}$
($\Delta t_{out}$ the output interval, $k$ integer) and on the final time: when
$t_n + H$ reaches the next of them, or ends within $10^{-12} H$ of it, $H$
becomes $t_k - t_n$ and the time after the step is $t_k$ itself.  The map of
the step is kept: every $h_{\ell_c}$ only shrinks (up to the $10^{-12}$ of a
stretched step), so every cell stays within its limit, and the step is the
same scheme with a shorter $H$, conservative as any other.

A macro step whose
$H$ a redo halves does not land: a later macro step reaches the instant.  The
instants depend only on the time, and the map only on the state and on the run
counter, so a restart from a solution written with its counters goes on as the uninterrupted run (with $k > 1$, when
it falls on an iteration where the map is rebuilt).

## References

[16] Castro: `change_max` (1.1 by default, `Source/driver/_cpp_parameters`) in the check before and after the advance of `Source/driver/Castro_advance.cpp`, the fall of the time step tolerated within a step; `retry_subcycle_factor` (0.5) in `Source/driver/Castro_advance_ctu.cpp`, with `dt_cutoff` (1e-12) on the landing of the sub-steps, https://github.com/AMReX-Astro/Castro, commit 371ba40.

[18] SeisSol, `docs/local-timestepping.rst` (the maximum difference property), https://github.com/SeisSol/SeisSol, commit a526776.

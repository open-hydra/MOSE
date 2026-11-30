# MUSCL Reconstruction

First- and second-order spatial accuracy is available. The second-order accuracy is achieved through piecewise-linear reconstruction (MUSCL — Monotone Upstream-centred Schemes for Conservation Laws).

At each cell interface the algorithm uses a four-point stencil
$\{i{-}1,\;i,\;i{+}1,\;i{+}2\}$ and proceeds as follows:

1. Compute slopes from consecutive cell values and physical spacings
   $\Delta l_0,\,\Delta l_1,\,\Delta l_2$:

$$
s_0 = \frac{P_i - P_{i-1}}{\Delta l_0},\qquad
s_1 = \frac{P_{i+1} - P_i}{\Delta l_1},\qquad
s_2 = \frac{P_{i+2} - P_{i+1}}{\Delta l_2}
$$

2. Limit the slopes to prevent spurious oscillations near
   discontinuities:

$$
\bar{s}_L = \phi(s_1,\, s_0),\qquad
\bar{s}_R = \phi(s_2,\, s_1)
$$

   where $\phi$ is the chosen limiter function (see [Flux Limiters](limiters.md)).

3. Bound the limited slopes so that the value of each cell at both its faces
   lies between the value of the cell and that of the neighbour across the
   face, on a line of cells of any lengths: the change over half the cell is at
   most the jump to each neighbour [15],

$$
|\bar{s}_L|\,\delta l_L \le \min\bigl(|P_{i+1}-P_i|,\ |P_i-P_{i-1}|\bigr),\qquad
|\bar{s}_R|\,\delta l_R \le \min\bigl(|P_{i+2}-P_{i+1}|,\ |P_{i+1}-P_i|\bigr)
$$

   With $\phi(a,b) = \varphi(r)\,a$, $r = b/a$, the limiter takes, for $r > 0$,
   $\varphi \le \Delta l_a/\delta l$ and $\varphi \le r\,\Delta l_b/\delta l$,
   where $\Delta l_a$ and $\Delta l_b$ are the spacings of the slopes $a$ and $b$
   and $\delta l$ is the distance from the centre of the cell to the face: for
   the cell of length $h_i$ before the face, $\varphi \le (h_i + h_{i+1})/h_i$
   and $\varphi \le r\,(h_{i-1} + h_i)/h_i$. On a line of equal cells the bounds
   are $\varphi \le 2$ and $\varphi \le 2r$, the edges of the TVD region of Sweby's
   diagram [16], and the slope is the limiter's own; for
   data linear along the line $r = 1$, where no bound acts. The two faces of a
   cell take the same slope, except at the boundary faces below, which take a
   slope of their own. Minmod never exceeds the bounds and does not take them.
   The faces of symmetry planes and walls, whose ghost cell is the mirror
   image of the cell, and of the supersonic inflows (supersonic inlet, choked nozzle), whose
   ghost cell holds the inflow state and whose slopes are differences of index,
   take the bounds of a line of equal cells, 2 and 2: the limiter's own slope,
   which keeps their face value between the cell and the ghost cell.

4. Reconstruct interface values:

$$
P_L = P_i     + \beta\,\bar{s}_L\,\delta l_L,\qquad
P_R = P_{i+1} - \beta\,\bar{s}_R\,\delta l_R
$$

   where $\delta l_L,\,\delta l_R$ are half the lengths of cells $i$ and $i{+}1$
   along the line (the length of a cell along a direction is that of its mean
   edge in that direction), the spacings $\Delta l$ are the means of the lengths
   of two consecutive cells, and $\beta$ is a blending parameter
   controlled by the shock detector.

!!! note "Role of β"

    $\beta = 1$ recovers the full second-order MUSCL scheme.
    $\beta = 0$ reduces reconstruction to first order (donor-cell),
    which is used in the immediate vicinity of shocks.
    The [shock-detection sensor](shock-detection.md) sets $\beta$.

The reconstruction is one-dimensional along the grid lines: it treats the cell
centres of a line and the faces between them as points of a straight line,
spaced by the cell lengths. Where the centre of a face lies off the chord
between the two cell centres by a fraction of the cell size that refinement
does not reduce, the offset alone makes the face value of a linear field wrong
by that fraction of the cell size times the gradient across the chord: there
the reconstruction is of first order.

On grids whose cells are skewed the other
way of their neighbours the face centres lie off the chords on alternate sides,
the errors of the two faces of a cell add up, and the truncation error of the
cell does not converge. The error of the solution converges nonetheless: on
the zigzag grids of the
[manufactured solutions on skewed grids](../../../vv/2D-mms-skewed.md), whose face
centres lie up to 0.3 cell sizes off the chords at every refinement, the
observed $L_2$ orders on the finest pair are 0.97 to 1.10.

Diskin and Thomas
report the same behaviour for node-centred schemes on perturbed mixed-element
grids, where their edge-based flux integration is of first order: truncation
errors that do not converge, discretization errors that converge at first
order [18, Sec. VII.C]. On the same grids five of their six cell-centred
schemes, which reconstruct the face values from the value and the gradient of
each cell and take the flux at the face centre, keep the second order
[18, Sec. III, VII.C and X].

At the first interior face the slope behind the first cell, $s_0$ or $s_2$,
takes the ghost cell of the boundary face. Behind a zero-gradient face (unused
faces, and the inlets and outlets but the velocity inlet) the ghost value is that of the first cell: that slope is
zero, and every limiter gives zero with a zero argument, so the reconstruction
of the first interior face is of first order on the side of the first cell.

Behind a face with an assigned state the ghost cell is the first cell mirrored through
the face (see *Gradient Computation for Diffusive Fluxes*): it has the length
of the first cell across the face, which is then the spacing $\Delta l_0$ (or
$\Delta l_2$) of the slope behind the first cell, and its centre lies that far
from the centre of the first cell. Along a straight grid line the slope is then
that of the field for the quantities of the file; for the turbulence variables
and the soot, whose specific value is that of the first cell, the slope of
$(\rho\phi)$ is $\phi_1$ times that of the density.

!!! note "Choosing the reconstruction"

    MUSCL limits the slopes with one of the [flux limiters](limiters.md), van Leer
    by default; the first-order reconstruction sets every slope to zero (donor-cell).

## References

[1] B. van Leer, "Towards the ultimate conservative difference scheme. V. A second-order sequel to Godunov's method," *J. Comput. Phys.*, 32(1), 1979.

[15] M. Berger, M. J. Aftosmis, S. M. Murman, "Analysis of slope limiters on irregular grids," AIAA Paper 2005-0490, 43rd AIAA Aerospace Sciences Meeting, Reno, 2005, §III.A, Eq. (13)–(19): the TVD condition on the limited slope of a cell of a non-uniform grid, at most $\min\{2(u_{i+1}-u_i)/h_i,\ 2(u_i-u_{i-1})/h_i\}$ for monotone increasing data (Eq. 19, a maximum value as p. 8 reads it), with the forward Euler step of the upwind scheme for Courant numbers up to 1/2 (Eq. 17).

[16] X. Zeng, "A general approach to enhance slope limiters on non-uniform rectilinear grids," arXiv:1301.0967v2, 2014, Eq. (2.13), (3.11) and §3.3 (Sweby's diagram on non-uniform grids).

[18] B. Diskin, J. L. Thomas, "Comparison of node-centered and cell-centered unstructured finite-volume discretizations: inviscid fluxes," 48th AIAA Aerospace Sciences Meeting, Orlando, FL, 2010 (NASA NTRS 20100003409).

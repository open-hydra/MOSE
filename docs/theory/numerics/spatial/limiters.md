# Flux Limiters

Several limiter functions $\phi(a,b)$ are available.  All are expressed in
terms of the slope ratio $r = b\,/\,a$.

**MinMod**

$$
\phi(a,b) =
\begin{cases}
\operatorname{sign}(a)\,\min(|a|,\,|b|) & \text{if } a\,b > 0 \\
0 & \text{otherwise}
\end{cases}
$$

Most diffusive TVD limiter.  Strictly enforces monotonicity.

**Van Leer**

$$
\phi(a,b) = \frac{r + |r|}{1 + |r|}\;a
$$

Smooth, differentiable limiter.  Good balance of dissipation and accuracy.

**Van Albada**

$$
\phi(a,b) = \frac{r^2 + r}{1 + r^2}\;a
$$

Smooth, less dissipative than van Leer near local extrema. Unlike the others
it is not zero where the two slopes have opposite signs ($r < 0$): there the
bounds of step 3 do not apply, and the face value can lie outside the values
of the two cells of the face, on any mesh.

**MC (Monotonized Central)**

$$
\phi(a,b) =
\max\!\Bigl(0,\;\min\!\bigl(2r,\;\tfrac{1}{2}(1+r),\;2\bigr)\Bigr)\;a
$$

Symmetric TVD limiter that permits the steepest gradients within the TVD
region.

**Superbee**

$$
\phi(a,b) =
\max\!\Bigl(0,\;\min(2r,\,1),\;\min(r,\,2)\Bigr)\;a
$$

Sharpest TVD limiter; excellent at capturing steep gradients but may
introduce mild staircase artefacts.

---

## TVD Diagram

On a line of equal cells van Leer, MC, superbee and minmod lie in Sweby's TVD
region in the $(r,\,\phi)$ diagram; on other lines the bounds of the
reconstruction (step 3) keep them in the region that Zeng gives for lines of
cells of any lengths [16], and the forward Euler step of one-dimensional
advection is then TVD for Courant numbers up to 1/2 [15]:

| Limiter | Dissipation | Smoothness |
|---------|:-----------:|:----------:|
| MinMod | High | $C^0$ |
| Van Leer | Medium | $C^\infty$ |
| Van Albada | Medium-low | $C^\infty$ |
| MC | Low | $C^0$ |
| Superbee | Lowest | $C^0$ |

<figure>
  --8<-- "docs/theory/images/sweby.svg"
</figure>

## References

[2] P. K. Sweby, "High resolution schemes using flux limiters for hyperbolic conservation laws," *SIAM J. Numer. Anal.*, 21(5), 1984.

[15] M. Berger, M. J. Aftosmis, S. M. Murman, "Analysis of slope limiters on irregular grids," AIAA Paper 2005-0490, 43rd AIAA Aerospace Sciences Meeting, Reno, 2005, §III.A, Eq. (13)–(19): the TVD condition on the limited slope of a cell of a non-uniform grid, at most $\min\{2(u_{i+1}-u_i)/h_i,\ 2(u_i-u_{i-1})/h_i\}$ for monotone increasing data (Eq. 19, a maximum value as p. 8 reads it), with the forward Euler step of the upwind scheme for Courant numbers up to 1/2 (Eq. 17).

[16] X. Zeng, "A general approach to enhance slope limiters on non-uniform rectilinear grids," arXiv:1301.0967v2, 2014, Eq. (2.13), (3.11) and §3.3 (Sweby's diagram on non-uniform grids).

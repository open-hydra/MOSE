# Shock Detection

Near strong shocks the MUSCL reconstruction can produce oscillations even with TVD limiters. MOSE uses a Jameson-type pressure sensor to detect shocks and degrade to first order in their vicinity.

Two sensors are available, the one below (Tramel) and that of Chen. HLLC+Tramel and HLLE++ take the sensor below, HLLC+Chen and AUSM+M that of Chen, and the other Riemann solvers none ($\beta = 1$) unless a sensor is chosen.

## Sensor formulation

A $3\times 3\times 3$ stencil of pressures centred on cell $(i,j,k)$ is
used to compute second-order undivided differences in each coordinate
direction:

$$
\kappa_d =
\frac{|p_{+} - 2p_0 + p_{-}|}{p_{+} + 2p_0 + p_{-}},
\qquad d = 1, 2, 3
$$

The shock strength is the maximum over all directions:

$$
\sigma = \max(\kappa_1,\;\kappa_2,\;\kappa_3)
$$

## Blending function

The Tramel sensor gives $\beta$ with the threshold $\Delta = 20$, a fixed constant:

$$
\beta =
\begin{cases}
1 - \tanh\!\bigl(10\,(\sigma/\Delta)^3\bigr)
  & \text{if } \sigma < 1/\Delta \\[4pt]
0 & \text{otherwise}
\end{cases}
$$

Where the first case applies $\sigma/\Delta < 1/\Delta^2$, so the tanh term is below $2\cdot10^{-7}$:

- $\beta = 1$, to within $2\cdot10^{-7}$, where $\sigma < 1/\Delta$ — full second-order reconstruction
- $\beta = 0$ elsewhere — first-order (no reconstruction)

This $\beta$ is passed directly to the MUSCL reconstruction step, where
it multiplies the limited slope.

!!! note "Solver-level integration"
      Some Riemann solvers also use the shock-detection flag internally to tune their numerical dissipation, providing an additional layer of robustness.

## References

[3] A. Jameson, W. Schmidt, E. Turkel, "Numerical solution of the Euler equations by finite volume methods using Runge–Kutta time-stepping schemes," AIAA-81-1259, 1981.

[4] R. Tramel, R. Nichols, and P. Buning. "Addition of improved shock-capturing schemes to OVERFLOW 2.1." 19th AIAA Computational Fluid Dynamics. 2009. 3988.

# Solid Propellant Combustion

The grain combustion model stands apart from the other three: it is the only one whose mass flux does **not** come from a surface energy balance. A solid propellant carries its own oxidizer, so the surface is a deflagration front whose rate is set by the flame standing off it, and both the rate and the flame temperature are supplied as measured properties of the propellant rather than derived from the gas state.

The regression rate follows Saint-Robert's (Vieille's) law. MOSE evaluates it in **mass-flux form, normalised by a reference pressure**:

$$
\boxed{
\dot m = a\left(\frac{p_c}{p_{\mathrm{ref}}}\right)^{\!n}
}
$$

so that $a$ is the propellant mass flux at $p_c = p_{\mathrm{ref}}$. The wall is then held at the adiabatic flame temperature and the combustion products are injected with a prescribed composition:

$$
T_w = T_{\mathrm{af}},
\qquad
\omega_s = \dot m\,Y_{s,\mathrm{af}}.
$$

| Symbol | Description |
|---|---|
| $T_{\mathrm{af}}$ | adiabatic flame temperature of the propellant, imposed as the wall temperature |
| $a$ | burn-rate coefficient, as a **mass flux** in kg/(m²·s) |
| $n$ | pressure exponent |
| $p_{\mathrm{ref}}$ | reference pressure at which $a$ is quoted |
| $Y_{s,\mathrm{af}}$ | mass fractions of the combustion products |

!!! warning "The coefficient is a mass flux, not a linear rate"
    Burn-rate data is normally tabulated as a *linear* rate $\dot r = a_r\,p^n$ in mm/s. The coefficient of the model is $a = \rho_p\,a_r$, evaluated at $p_{\mathrm{ref}}$ and expressed in kg/(m²·s). The grain density is **not** applied by the model, so a linear coefficient in its place underestimates the injected mass by three orders of magnitude.

Unlike the gasifying surfaces, whose wall composition is inherited from the adjacent cell under the boundary-layer assumption, the grain surface imposes the **product composition** on the wall state, and the wall transport properties used for the conductive flux are evaluated from it. This is the physically right choice here: the gas at a burning grain surface *is* the flame product mixture.

!!! note "Enthalpy of the injected products"
    The energy flux returns to the gas the enthalpy the products carry,
    $\dot m\,h_{\mathrm{af}}$ with $h_{\mathrm{af}} = \sum_s Y_{s,\mathrm{af}}\,h_s(T_{\mathrm{af}})$,
    evaluated against the thermodynamic tables at the flame temperature: it follows
    from $T_{\mathrm{af}}$ and the product composition, and is the dominant term of the
    surface energy flux.

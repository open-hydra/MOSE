# Restriction and Prolongation

How a solution and a residual pass between two levels of the [grid hierarchy](index.md): restriction to the coarse level, prolongation back to the fine one.

## Restriction (fine → coarse)

Conservative volume averaging:

$$
\mathbf{U}_\text{coarse} =
\frac{1}{V_\text{coarse}}
\sum_{\text{fine}\,\in\,\text{coarse}}
\mathbf{U}_\text{fine}\;V_\text{fine}
$$

- 3-D: 8-cell average
- 2-D: 4-cell average (in the $i\!-\!j$ plane)
- 1-D: 2-cell average (along $i$)

Primitive variables on the coarse grid are recovered from the averaged
conservative state via Newton–Raphson, using the
fine-grid temperature as the initial guess.

## Prolongation (coarse → fine)

The coarse-grid solution is transferred to the next finer grid with
**cubic interpolation** (3-D), **biquadratic interpolation** (2-D, in the
$i\!-\!j$ plane), or **linear interpolation** (1-D, along $i$).

3-D interpolation weights:

$$
a_1 = \tfrac{27}{64},\quad
a_2 = \tfrac{9}{64},\quad
a_3 = \tfrac{3}{64},\quad
a_4 = \tfrac{1}{64}
$$

2-D interpolation weights:

$$
a_1 = \tfrac{9}{16},\quad
a_2 = \tfrac{3}{16},\quad
a_3 = \tfrac{1}{16}
$$

Each fine cell receives a weighted contribution from its parent coarse
cell and the surrounding neighbours, with the weight determined by the
fine cell's position within the coarse cell.

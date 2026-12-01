#!/usr/bin/env bash
# ctest UnityLewisDiffusion: the case on three grids against the reference (test/common/diffusion),
# with the tolerances of T [K] and of the mean pressure [Pa] on the finest grid
cd "$(dirname "${BASH_SOURCE[0]}")" && exec ../../common/diffusion/run.sh UnityLewisDiffusion 0.22 0.3

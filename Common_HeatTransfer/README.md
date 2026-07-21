# Common HeatTransfer Utilities

This folder contains reusable MLS/EFGM shape-function helpers:

- `efgm_shape_1d.m`
- `efgm_shape_2d.m`
- `efgm_shape_3d.m`

They are utility functions rather than standalone examples. The problem
folders remain the user-facing entry points.

## Purpose

The functions evaluate compact-support improved moving least-squares shape
functions and their spatial derivatives in one, two, and three dimensions.
They provide a consistent notation base for future EFGM extensions of the
finite-volume and finite-element reference examples.

## MLS Approximation

The generic EFGM field approximation is

```text
T^h(x) = sum_I phi_I(x) a_I
```

For node coordinates `x_I`, compact weights `w_I`, and basis vector `p`, the
shape functions are computed from

```text
A(x)   = sum_I w_I(x) p(x_I) p(x_I)^T
B_I(x) = w_I(x) p(x_I)
phi_I(x) = p(x)^T A(x)^(-1) B_I(x)
```

The helper functions also compute the derivatives needed for conductivity
matrices:

```text
dphi = dp*A^(-1)B - p*A^(-1)(dA)A^(-1)B + p*A^(-1)dB
```

## Basis Functions

The implemented bases are:

```text
1-D: [1, x]^T
2-D: [1, x, y, x*y]^T
3-D: [1, x, y, z, x*y, x*z, y*z, x*y*z]^T
```

Coordinates are internally scaled to the unit interval before forming the MLS
moment matrix. This reduces conditioning problems when physical dimensions have
different magnitudes.

## Weights and Supports

Each function uses tensor-product cubic B-spline weights with compact support.
The support widths are interpreted as full widths; the active support half
width is `supportWidth/2`.

If a local moment matrix is poorly conditioned, the utilities add a small
diagonal regularization before solving the local MLS system. This keeps field
evaluation robust near boundaries and in sparse support neighborhoods.

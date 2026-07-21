# 1D Linear Heat Transfer

Entry point:

```matlab
heat_transfer_1d_linear
```

This example solves a one-dimensional linear heat-conduction benchmark in both
steady and transient form. It compares:

- EFGM with Lagrange multiplier boundary enforcement (`EFGM-LMM`).
- EFGM with penalty boundary enforcement (`EFGM-PM`).
- Standard linear finite elements (`FEM`).
- Analytical steady and transient references.

## Governing Equations

For a bar `0 <= x <= L`, the transient equation is

```text
rho*c dT/dt - d/dx(k dT/dx) = qdot
```

The steady equation is

```text
-d/dx(k dT/dx) = qdot
```

with essential boundary conditions

```text
T(0,t) = T_L
T(L,t) = T_R
T(x,0) = T_init
```

For the default data, `k`, `rho`, `c`, and `qdot` are constant.

## EFGM Discretization

The EFGM approximation is

```text
T^h(x) = sum_I phi_I(x) a_I
```

with a linear MLS basis

```text
p(x) = [1, x]^T
```

and a compact truncated-Gaussian weight. The one-dimensional matrices are

```text
K_IJ = int_0^L k dphi_I/dx dphi_J/dx dx
M_IJ = int_0^L rho*c phi_I phi_J dx
f_I  = int_0^L qdot phi_I dx
```

Background cells are the intervals between adjacent nodes. They are used only
for Gauss integration; they do not define interpolatory finite elements for the
EFGM field.

Because MLS shape functions are not interpolatory, prescribed temperatures are
imposed through boundary shape-function rows:

```text
T(0) = phi(0)^T a
T(L) = phi(L)^T a
```

The LMM system is

```text
[K G; G^T 0] [a; lambda] = [f; Tbar]
```

The PM system is

```text
(K + alpha B^T B) a = f + alpha B^T Tbar
```

where `B` contains the boundary MLS rows.

## Transient Variant

The semi-discrete system is

```text
M da/dt + K a = f
```

and is advanced with the theta method. The default `theta = 0.5` gives
Crank-Nicolson. The penalty transient run uses two half backward-Euler startup
steps to reduce oscillations caused by the discontinuity between the initial
field and the prescribed boundary value.

## Outputs

The script writes PNG figures to `figures/`, including:

- `heat_transfer_1d_linear_efgm_lmm_versus_fem_11_nodes.png`
- `heat_transfer_1d_linear_efgm_pm_versus_fem_11_nodes.png`
- `heat_transfer_1d_linear_efgm_lmm_versus_fem_21_nodes.png`
- `heat_transfer_1d_linear_efgm_pm_versus_fem_21_nodes.png`

The MATLAB command window also prints steady-state point comparisons.

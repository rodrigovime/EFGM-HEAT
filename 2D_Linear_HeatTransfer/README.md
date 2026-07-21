# 2D Linear Heat Transfer

Entry point:

```matlab
heat_transfer_2d_linear
```

This example solves a square-plate linear heat-transfer benchmark in steady
state and transient form using MLS-based EFGM assembly on a structured
background grid. It compares:

- EFGM with Lagrange multiplier boundary enforcement (`EFGM-LMM`).
- EFGM with penalty boundary enforcement (`EFGM-PM`).

## Governing Equations

For a plate `0 <= x <= L`, `0 <= y <= W`,

```text
rho*c dT/dt - div(k grad T) = Q
```

The steady equation removes the storage term:

```text
-div(k grad T) = Q
```

Default boundary conditions are

```text
T = T1                         at x = 0
-k grad(T).n = 0               at y = 0
-k grad(T).n = h (T - T_inf)   at x = L and y = W
```

The transient initial condition is

```text
T(x,y,0) = T_i
```

## EFGM Discretization

The field approximation is

```text
T^h(x,y) = sum_I phi_I(x,y) a_I
```

The shared helper `Common_HeatTransfer/efgm_shape_2d.m` evaluates the IMLS
shape functions and derivatives with a bilinear scaled-coordinate basis:

```text
p(x,y) = [1, x, y, x*y]^T
```

Domain matrices are assembled over structured background cells:

```text
K_IJ = int_Omega k grad(phi_I).grad(phi_J) dOmega
M_IJ = int_Omega rho*c phi_I phi_J dOmega
F_I  = int_Omega Q phi_I dOmega
```

Convection on the right and top boundaries adds

```text
K_IJ += int_Gamma_h h phi_I phi_J dGamma
F_I  += int_Gamma_h h T_inf phi_I dGamma
```

## Boundary Variants

The prescribed left boundary is sampled through MLS boundary rows `C`, where
each row evaluates the physical temperature at a boundary node:

```text
Tbar_i = phi(x_i,y_i)^T a
```

The LMM system is

```text
[K C^T; C 0] [a; lambda] = [F; g]
```

The PM system is

```text
(K + alpha C^T C) a = F + alpha C^T g
```

The penalty factor is scaled from the assembled stiffness diagonal.

## Transient Variant

The transient equation is advanced by Crank-Nicolson:

```text
(M + theta dt K) a^(n+1)
  = (M - (1-theta) dt K) a^n + dt F
```

with `theta = 0.5`. Because the coefficients are not nodal temperatures, the
history is stored after reconstructing physical temperatures at the grid nodes.

## Outputs

The script writes one vertical-profile PNG for each method, grid, and sampled
`x/L` line, for example:

- `heat_transfer_2d_linear_lmm_81_nodes_x_l_0_25.png`
- `heat_transfer_2d_linear_lmm_289_nodes_x_l_1_00.png`
- `heat_transfer_2d_linear_pm_81_nodes_x_l_0_50.png`
- `heat_transfer_2d_linear_pm_289_nodes_x_l_1_00.png`

The MATLAB command window prints steady-state temperatures at selected points.

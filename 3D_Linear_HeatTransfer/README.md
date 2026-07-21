# 3D Linear Heat Transfer

Entry point:

```matlab
heat_transfer_3d_linear
```

This Chapter 6 reconstruction solves a linear heat-transfer problem on a cube
using MLS-based EFGM.

## Governing Equations

For a cube `0 <= x <= L`, `0 <= y <= W`, `0 <= z <= H`,

```text
rho*C dT/dt - div(k grad T) = Q
```

The steady equation is

```text
-div(k grad T) = Q
```

The default boundary interpretation used by the script is the one consistent
with the geometry and the published asymmetric steady table:

```text
T = Ts                         at x = 0
-k grad(T).n = 0               at z = 0
-k grad(T).n = h (T - T_inf)   at x = L, y = 0, y = W, z = H
```

The script also keeps a `printed_symmetric` switch for the alternative printed
surface mapping.

## EFGM Discretization

The implemented field approximation is

```text
T^h(x,y,z) = sum_I phi_I(x,y,z) a_I
```

with

```text
K_IJ = int_Omega k grad(phi_I).grad(phi_J) dOmega
M_IJ = int_Omega rho*C phi_I phi_J dOmega
F_I  = int_Omega Q phi_I dOmega
```

The shared helper `Common_HeatTransfer/efgm_shape_3d.m` evaluates trilinear
scaled-coordinate MLS shape functions and gradients. Domain matrices are
integrated over structured 3-D background cells. Convection is integrated over
the active boundary faces. The prescribed `x = 0` temperature is enforced with
Lagrange multipliers built from MLS boundary rows.

## Transient Variant

The transient system uses the theta method with `theta = 0.5`:

```text
(M/dt + theta K) T^(n+1)
  = (M/dt - (1-theta)K) T^n + F
```

## Outputs

The script writes:

- `heat_transfer_3d_linear_center_history.png`
- `heat_transfer_3d_linear_transient_profiles.png`

The command window prints steady benchmark comparisons at selected coordinates.

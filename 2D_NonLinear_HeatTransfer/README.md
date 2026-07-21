# 2D Nonlinear Heat Transfer

Entry point:

```matlab
heat_transfer_2d_nonlinear
```

This Chapter 5 reconstruction solves a two-dimensional nonlinear rectangular
heat-transfer problem with MLS-based EFGM assembly and Picard iteration. The
supplied scan omits the original geometry figure, input table, and numerical
results, so the script is clearly labeled as a demonstration/reference dataset.

## Governing Equations

For a rectangle `Omega`,

```text
rho(T)c(T) dT/dt - div(k(T) grad T) = Q
```

The steady equation is

```text
-div(k(T) grad T) = Q
```

The demonstration case prescribes temperatures on all four sides. The corner
convention is implemented explicitly: x-face values take precedence at
discontinuous corners.

Default material laws are

```text
k(T)   = k0 (1 + beta1 T)
c(T)   = C0 (1 + beta2 T)
rho(T) = rho0 (1 - beta3 T)
```

The script also keeps the literal printed conductivity option
`k(T) = k0 T` through the `conductivityModel` setting, but the corrected form
is used by default because it is dimensionally consistent.

## EFGM Discretization

The field approximation is

```text
T^h(x,y) = sum_I phi_I(x,y) a_I
```

with the same 2-D IMLS helper used by the linear plate example:

```text
p(x,y) = [1, x, y, x*y]^T
```

At each Picard iteration, the current coefficient vector defines the Gauss
point reference temperature. The nonlinear matrices are then assembled as

```text
K_IJ(T_ref) = int_Omega k(T_ref) grad(phi_I).grad(phi_J) dOmega
M_IJ(T_ref) = int_Omega rho(T_ref)c(T_ref) phi_I phi_J dOmega
F_I         = int_Omega Q phi_I dOmega
```

## Boundary Enforcement

The current implementation uses Lagrange multipliers for all prescribed
boundary rows:

```text
[K C^T; C 0] [a; lambda] = [F; g]
```

The matrix `C` is assembled by evaluating MLS shape functions at the boundary
nodes. This enforces physical temperatures, not raw MLS coefficients.

## Steady and Transient Variants

The steady solve iterates until the coefficient update satisfies the configured
Picard tolerance. The transient solve uses backward Euler with Picard-updated
matrices at every time step:

```text
(M(T_ref)/dt + K(T_ref)) a^(n+1)
  = M(T_ref)/dt a^n + F
```

Physical temperatures are reconstructed from the final coefficient vectors for
tables, contour plots, center histories, and profiles.

## Outputs

The script writes:

- `heat_transfer_2d_nonlinear_solution.png`
- `heat_transfer_2d_nonlinear_centerline_profiles.png`

The first figure contains a steady contour and center-temperature history. The
second figure shows centerline profiles at the selected report times.

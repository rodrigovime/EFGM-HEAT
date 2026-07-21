# 3D Nonlinear Heat Transfer

Entry point:

```matlab
heat_transfer_3d_nonlinear
```

This Chapter 7 reconstruction solves a nonlinear heat-transfer problem on a
cube using MLS-based EFGM with Picard iterations for temperature-dependent
properties.

## Governing Equations

```text
rho(T)c(T) dT/dt - div(k(T) grad T) = Q
```

The steady equation is

```text
-div(k(T) grad T) = Q
```

Default boundary conditions are

```text
T = Ts                         at x = 0
-k(T) grad(T).n = h(T-T_inf)   at x = L, y = 0, y = W, z = 0, z = H
```

Default material laws are

```text
k(T)   = k0 (1 + beta1 T)
c(T)   = C0 (1 + beta2 T)
rho(T) = rho0 (1 - beta3 T)
```

## EFGM Discretization

The implemented approximation is

```text
T^h(x,y,z) = sum_I phi_I(x,y,z) a_I
```

with trilinear scaled-coordinate MLS shape functions from
`Common_HeatTransfer/efgm_shape_3d.m`. Each Picard iteration assembles

```text
K_IJ(T_ref) = int_Omega k(T_ref) grad(phi_I).grad(phi_J) dOmega
M_IJ(T_ref) = int_Omega rho(T_ref)c(T_ref) phi_I phi_J dOmega
F_I         = int_Omega Q phi_I dOmega
```

Convection is integrated over the five non-Dirichlet faces. The prescribed
`x = 0` temperature is enforced with Lagrange multipliers because EFGM
coefficients are not interpolatory nodal values. The default grid is `5x5x5`
so the nonlinear transient run remains practical while retaining all published
sample coordinates.

## Steady and Transient Variants

The steady solution uses Picard iteration until the relative change satisfies
the configured tolerance. The transient solve uses backward Euler and repeats
the Picard process at every time step:

```text
(M(T_ref)/dt + K(T_ref)) T^(n+1)
  = M(T_ref)/dt T^n + F
```

## Outputs

The script writes:

- `heat_transfer_3d_nonlinear_center_history.png`
- `heat_transfer_3d_nonlinear_transient_profiles.png`

The command window reports steady benchmark comparisons and the maximum Picard
iteration count used during the transient solve.

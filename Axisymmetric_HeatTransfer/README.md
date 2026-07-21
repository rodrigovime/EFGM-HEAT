# Axisymmetric Heat Transfer

Entry point:

```matlab
heat_transfer_axisymmetric
```

This Chapter 8 reconstruction contains two axisymmetric cases:

- Case I: radial heat conduction in a solid cylinder with constant properties.
- Case II: nonlinear axisymmetric heat transfer in an `(r,z)` cylinder.

Both cases use MLS-based EFGM discretizations with cylindrical integration
weights.

## Case I Governing Equations

For radial conduction in a cylinder of radius `R`, per unit length,

```text
rho*c dT/dt = (1/r) d/dr(k r dT/dr) + qdot
```

The steady equation is

```text
-(1/r) d/dr(k r dT/dr) = qdot
```

with

```text
dT/dr = 0       at r = 0
T = T_boundary  at r = R
T(r,0) = T_initial
```

The script includes the corrected physical assumptions documented in the code
header and compares against an exact steady solution and a Bessel-series
transient centerline check.

## Case II Governing Equations

For the axisymmetric `(r,z)` domain,

```text
rho(T)c(T) dT/dt =
    (1/r) d/dr(k(T) r dT/dr) + d/dz(k(T) dT/dz) + qdot
```

Default boundary conditions are

```text
dT/dr = 0                         at r = 0
T = T_bottom                      at z = 0
-k(T) grad(T).n = h(T-T_inf)      at r = R and z = L
```

The nonlinear properties are

```text
k(T)   = k0 (1 + betaK T)
c(T)   = cp0 (1 + betaCp T)
rho(T) = rho0 (1 - betaRho T)
```

## Axisymmetric EFGM Discretization

The implementation uses the MLS
approximation

```text
T^h(r,z) = sum_I phi_I(r,z) a_I
```

but the weak-form integrals are weighted by the cylindrical Jacobian:

```text
K_IJ = int_Omega 2*pi*r*k grad(phi_I).grad(phi_J) dOmega
M_IJ = int_Omega 2*pi*r*rho*c phi_I phi_J dOmega
F_I  = int_Omega 2*pi*r*qdot phi_I dOmega
```

Convection on a boundary segment adds

```text
K_IJ += int_Gamma 2*pi*r*h phi_I phi_J dGamma
F_I  += int_Gamma 2*pi*r*h T_inf phi_I dGamma
```

For Case I this reduces to a 1-D radial EFGM weak form with the same `2*pi*r`
weight. For Case II the side and top convection terms are integrated with
cylindrical boundary weights. The bottom prescribed temperature is enforced
with Lagrange multipliers at the bottom boundary nodes.

## Outputs

The script writes:

- `heat_transfer_axisymmetric_case1_steady.png`
- `heat_transfer_axisymmetric_case1_transient.png`
- `heat_transfer_axisymmetric_case2_steady.png`
- `heat_transfer_axisymmetric_case2_transient.png`

The command window prints steady and transient benchmark tables for both cases.

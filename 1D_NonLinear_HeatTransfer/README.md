# 1D Nonlinear Heat Transfer

Entry point:

```matlab
heat_transfer_1d_nonlinear
```

This example extends the 1-D benchmark to temperature-dependent material
properties and compares `EFGM-LMM`, `EFGM-PM`, and FEM solutions.

## Governing Equations

The transient nonlinear equation is

```text
rho(T)c(T) dT/dt - d/dx(k(T) dT/dx) = Qdot
```

The steady equation is

```text
-d/dx(k(T) dT/dx) = Qdot
```

with

```text
T(0,t) = T_L
T(L,t) = T_R
T(x,0) = T_init
```

The default material laws are

```text
k(T)   = k0 (1 + beta1 T)
c(T)   = C0 (1 + beta2 T)
rho(T) = rho0 (1 - beta3 T)
```

## EFGM Discretization

The MLS approximation uses a linear basis and compact exponential weights:

```text
T^h(x) = sum_I phi_I(x) a_I
```

The nonlinear EFGM matrices are assembled from the current Picard reference
temperature:

```text
K_IJ(T_ref) = int_0^L k(T_ref) dphi_I/dx dphi_J/dx dx
M_IJ(T_ref) = int_0^L rho(T_ref)c(T_ref) phi_I phi_J dx
f_I         = int_0^L Qdot phi_I dx
```

At each Picard iteration, the field temperature at a Gauss point is recovered
from the MLS coefficients before evaluating `k`, `rho`, and `c`.

## Boundary Variants

The same two essential-boundary strategies are implemented:

```text
EFGM-LMM: [K C^T; C 0] [a; lambda] = [f; g]
EFGM-PM:  (K + alpha C^T C) a = f + alpha C^T g
```

Here `C` contains the MLS boundary rows at `x = 0` and `x = L`.

## Steady and Transient Variants

The steady solve uses Picard iteration. The transient solve uses backward Euler
with Picard-updated matrices at every time step:

```text
(M(T_ref)/dt + K(T_ref)) a^(n+1)
  = M(T_ref)/dt a^n + f
```

A Kirchhoff-transform analytical solution is included for the steady case when
the corrected linear-in-temperature conductivity law is used.

## Outputs

The script writes PNG figures to `figures/`, including steady and transient
comparisons for 21-node and 41-node grids:

- `heat_transfer_1d_nonlinear_steady_21_nodes.png`
- `heat_transfer_1d_nonlinear_steady_41_nodes.png`
- `heat_transfer_1d_nonlinear_transient_lmm_21_nodes.png`
- `heat_transfer_1d_nonlinear_transient_pm_21_nodes.png`
- `heat_transfer_1d_nonlinear_transient_lmm_41_nodes.png`
- `heat_transfer_1d_nonlinear_transient_pm_41_nodes.png`

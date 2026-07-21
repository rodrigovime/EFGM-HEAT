# Moving Heat Source

Entry point:

```matlab
heat_transfer_moving_source
```

This example solves a moving Gaussian heat-source problem on the upper half of
a thin plate. It uses an overset IEFG formulation with:

- a coarse fixed background grid (`BG`);
- a fine moving patch grid (`PC`) around the heat source;
- improved moving least squares (`IMLS`) shape functions;
- continuous-decomposition coupling (`CDC`) between the two grids.

The script exports one PNG per second, including `t = 0`, and rebuilds an
animated GIF with a shared temperature scale and the `jet` colormap.

## Governing Equation

On the physical plate, the transient heat equation is

```text
rho*c dT/dt - div(k grad T) = Q(x,y,t)
```

The moving Gaussian source is

```text
Q(x,y,t) = QT/(pi r0^2) exp(-((x - u t)^2 + (y - y_s)^2)/r0^2)
```

where `u` is the source speed, `QT` is total power, and `r0` is the Gaussian
radius.

On the moving patch grid, the ALE-like form introduces the patch velocity
`v_pc`:

```text
rho*c (dT/dt - v_pc.grad(T)) - div(k grad T) = Q
```

This gives the discrete patch system

```text
(C/dt + K - A + P) T_pc^(n+1)
  = C/dt T_pc^n + F_Q + F_P
```

where

```text
A_IJ = int_Omega rho*c phi_I (v_pc.grad(phi_J)) dOmega
```

The background system has no moving-source load and no advection term:

```text
(C/dt + K + P) T_bg^(n+1) = C/dt T_bg^n + F_P
```

## IMLS Discretization

Both the background and patch fields use a bilinear MLS basis:

```text
p(x,y) = [1, x, y, x y]^T
T^h(x,y) = sum_I phi_I(x,y) a_I
```

The implementation scales coordinates before forming the local moment matrix.
This improves conditioning for the rectangular plate dimensions:

```text
A(x,y) = sum_I w_I p_I p_I^T
B_I(x,y) = w_I p_I
phi_I(x,y) = p(x,y)^T A(x,y)^(-1) B_I(x,y)
```

Square compact supports and tensor-product cubic B-spline weights are used.
If a local MLS moment matrix becomes poorly conditioned, a small regularization
term is added before solving.

## CDC Coupling

The overlap between background and patch is coupled by alternating trace
constraints. On a coupling boundary `Gamma`, a penalty term adds

```text
P_IJ = int_Gamma h_p phi_I phi_J dGamma
F_I  = int_Gamma h_p phi_I Tbar dGamma
```

where `Tbar` is the trace from the other grid. The code iterates between the
background and patch systems until the combined boundary-trace change is below
`tolCDC` or the maximum CDC iteration count is reached.

## Time and Output Settings

The default time step is chosen so that the heat source travels at most about
`0.2h` per step on the background grid. The final time is `50 s`.

Output frames are sampled with:

```matlab
tsave = 0:1:tf;
```

The script stores all frames first, computes one global color scale, then
exports:

- `moving_heat_source_t_000p0s.png`
- `moving_heat_source_t_001p0s.png`
- ...
- `moving_heat_source_t_050p0s.png`
- `moving_heat_source.gif`

The GIF uses the `jet` colormap and a fixed color scale across all frames.

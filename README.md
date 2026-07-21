# HeatTransfer

MATLAB heat-transfer examples organized by problem family. The repository
contains steady and transient calculations for linear, nonlinear, 1-D, 2-D,
3-D, axisymmetric, and moving heat-source problems.

The original working folder was named `EFGM`; the publication-facing project
name is `HeatTransfer`. The examples now use EFGM/MLS as the primary solver
family. Published FEM/FV values, when available, are retained as comparison
data.

## Repository Layout

| Folder | Main entry point | Implemented methods | Main outputs |
|---|---|---|---|
| `1D_Linear_HeatTransfer/` | `heat_transfer_1d_linear` | EFGM-LMM, EFGM-PM, FEM, analytical reference | transient profile PNGs |
| `1D_NonLinear_HeatTransfer/` | `heat_transfer_1d_nonlinear` | EFGM-LMM, EFGM-PM, FEM, analytical steady reference | steady and transient PNGs |
| `2D_Linear_HeatTransfer/` | `heat_transfer_2d_linear` | EFGM-LMM and EFGM-PM | vertical profile PNGs |
| `2D_NonLinear_HeatTransfer/` | `heat_transfer_2d_nonlinear` | EFGM-LMM with Picard nonlinearity | contour/history/profile PNGs |
| `3D_Linear_HeatTransfer/` | `heat_transfer_3d_linear` | 3-D EFGM-LMM | center-history and profile PNGs |
| `3D_NonLinear_HeatTransfer/` | `heat_transfer_3d_nonlinear` | nonlinear 3-D EFGM-LMM with Picard iteration | center-history and profile PNGs |
| `Axisymmetric_HeatTransfer/` | `heat_transfer_axisymmetric` | radial and `(r,z)` axisymmetric EFGM-LMM | case I/II PNGs |
| `MovingHeatSource_HeatTransfer/` | `heat_transfer_moving_source` | overset IEFG/IMLS with CDC coupling | one PNG per second plus GIF |
| `Common_HeatTransfer/` | `efgm_shape_1d`, `efgm_shape_2d`, `efgm_shape_3d` | reusable MLS shape-function utilities | no figures |

Every problem folder contains its own `figures/` subfolder. New figure exports
use lower-case `heat_transfer_*` filenames so they are easy to identify in a
GitHub repository. Legacy duplicate figures from earlier local runs are ignored
by `.gitignore`.

## Requirements

- MATLAB R2020b or newer is recommended for the full repository.
- The non-moving scripts use only base MATLAB syntax available in R2016b+.
- No extra MATLAB toolboxes are required.

MATLAB startup warnings about unrelated folders on your personal path do not
come from this repository. They can be removed by cleaning the MATLAB path, but
they do not affect these examples.

## Quick Start

From the repository root:

```matlab
addpath(genpath(pwd))
heat_transfer_1d_linear
```

To run all examples:

```matlab
run_all_heat_transfer_examples
```

The moving heat-source example is much slower than the rest. For a faster
documentation or syntax pass:

```matlab
run_all_heat_transfer_examples('IncludeMovingSource',false)
```

## Unified Notation

The documentation uses the following notation across all folders:

| Symbol | Meaning |
|---|---|
| `T` | temperature field |
| `T0` or `T_ini` | initial temperature |
| `k` or `k(T)` | thermal conductivity |
| `rho` or `rho(T)` | density |
| `c` or `c(T)` | specific heat |
| `qdot` or `Q` | volumetric heat generation |
| `h` | convection coefficient |
| `T_inf` | ambient temperature for convection |
| `dt` | time step |
| `theta` | theta-method parameter (`0.5` is Crank-Nicolson, `1` is backward Euler) |
| `phi_I` | MLS/EFGM shape function associated with node `I` |
| `a_I` | EFGM coefficient associated with node `I`; this is not generally a nodal temperature |

## Governing Equations

The common transient heat equation is

```text
rho(T)c(T) dT/dt - div(k(T) grad T) = qdot
```

For linear problems, `k`, `rho`, and `c` are constants. For steady problems the
storage term is removed:

```text
-div(k(T) grad T) = qdot
```

Boundary conditions appear in three standard forms:

```text
T = Tbar                              on Gamma_T
-k grad(T).n = qbar                   on Gamma_q
-k grad(T).n = h (T - T_inf)          on Gamma_h
```

The weak form used by Galerkin EFGM, FEM, and the corresponding finite-volume
balance is obtained by weighting the equation, integrating over the domain, and
adding the natural flux/convection terms on the boundary.

## EFGM / MLS Discretization

In the EFGM examples, the temperature field is reconstructed from moving least
squares shape functions:

```text
T^h(x) = sum_I phi_I(x) a_I
```

For a basis `p(x)`, nodal coordinates `x_I`, and compact weights `w_I(x)`,

```text
A(x)   = sum_I w_I(x) p(x_I) p(x_I)^T
B_I(x) = w_I(x) p(x_I)
phi_I(x) = p(x)^T A(x)^(-1) B_I(x)
```

The assembled transient EFGM system has the same matrix form as a Galerkin FEM
system, but the shape functions are non-interpolatory:

```text
M da/dt + K(a) a = f(a)
```

with

```text
M_IJ = int_Omega rho*c phi_I phi_J dOmega
K_IJ = int_Omega k grad(phi_I).grad(phi_J) dOmega
f_I  = int_Omega qdot phi_I dOmega
```

Convection adds

```text
K_IJ += int_Gamma_h h phi_I phi_J dGamma
f_I  += int_Gamma_h h T_inf phi_I dGamma
```

Dirichlet data cannot be imposed by assigning EFGM coefficients directly,
because `a_I` are MLS coefficients rather than nodal values. Two boundary
variants are used:

```text
LMM: [K G; G^T 0] [a; lambda] = [f; g]
PM:  (K + alpha G G^T) a = f + alpha G g
```

For nonlinear material laws, the matrices are evaluated with the current
temperature estimate and solved by Picard iteration until the relative change
falls below the configured tolerance.

Transient integration uses the theta method:

```text
(M/dt + theta K) a^(n+1)
  = (M/dt - (1-theta)K) a^n + f
```

The moving heat-source code adds an ALE-like patch advection matrix on the
moving local grid and exchanges traces between the background and patch domains
through a penalty-based CDC iteration.

## Implementation Status

The folder READMEs document the governing equations and EFGM discretization for
each problem. The scripts assemble MLS-based Galerkin matrices over structured
background cells, 3-D background cells, or axisymmetric background cells.
Dirichlet conditions are enforced with Lagrange multipliers or penalty terms,
depending on the variant. For nonlinear material laws, matrices are rebuilt
inside Picard iterations.

Some source chapters are incomplete or internally inconsistent. The code
therefore records the assumptions used to reconstruct those problems, and the
published FEM/LMM/PM table values are used as comparison data rather than as a
claim of bit-for-bit reproduction of an unavailable original code.

## GitHub Publishing Checklist

From this folder:

```powershell
git init
git add .
git commit -m "Prepare HeatTransfer MATLAB examples"
```

Then create a repository on GitHub and push:

```powershell
git remote add origin https://github.com/<your-user>/HeatTransfer.git
git branch -M main
git push -u origin main
```

If you use the GitHub CLI:

```powershell
gh repo create HeatTransfer --public --source=. --remote=origin --push
```

No license file has been added because license choice is a project ownership
decision. Add one before publishing if you want others to reuse the code under
explicit terms.

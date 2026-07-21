function heat_transfer_1d_linear
%HEAT_TRANSFER_1D_LINEAR Compare 1-D heat-conduction solutions from EFGM and FEM.
% This script solves a one-dimensional linear heat-conduction benchmark in
% both steady and transient form. The same physical problem is solved with:
%   1. EFGM using Lagrange multipliers (LMM) to impose Dirichlet BCs.
%   2. EFGM using a penalty method (PM) to impose Dirichlet BCs.
%   3. Standard linear finite elements (FEM) as a reference solution.
%
% The goal of the file is twofold:
%   1. Reproduce tabulated temperatures at selected points in the bar.
%   2. Plot transient temperature fields so the EFGM variants can be
%      compared directly against a conventional FEM discretization.
%
% A few implementation details are important when reading this file:
%   - EFGM unknowns are MLS coefficients, not nodal temperatures.
%   - Dirichlet boundary conditions therefore cannot be imposed by simply
%     prescribing "node values" as in an interpolatory FEM basis.
%   - The transient EFGM penalty formulation uses a short Rannacher
%     start-up (two half backward-Euler steps) to damp initial
%     Crank-Nicolson oscillations caused by incompatible initial and
%     boundary data.

% Reset the MATLAB session so every run starts from a clean state.
clc; clearvars; close all;

% ------------------------------------------------------------------------
% Problem definition
% ------------------------------------------------------------------------
% All physical and numerical settings are grouped into a single structure.
% This keeps helper-function signatures compact and guarantees that every
% routine uses the same parameter set.
par.L      = 1.0;        % Physical length of the 1-D domain [m].
par.k      = 386.0;      % Thermal conductivity k [W/(m*C)].
par.rho    = 8954.0;     % Material density rho [kg/m^3].
par.c      = 383.1;      % Specific heat c [J/(kg*C)].
par.qvol   = 1.0e5;      % Uniform volumetric heat generation q [W/m^3].
par.TL     = 100.0;      % Prescribed temperature at x = 0 [C].
par.TR     = 0.0;        % Prescribed temperature at x = L [C].
par.Tinit  = 0.0;        % Initial temperature field for transient runs [C].
par.dt     = 100.0;      % Time-step size used in transient integration [s].
par.theta  = 0.5;        % Theta-method parameter; 0.5 = Crank-Nicolson.
par.nGauss = 4;          % Gauss points per background cell / FEM element.
par.nSeries = 200;       % Fourier terms used in the transient analytical solution.

% ------------------------------------------------------------------------
% EFGM / MLS controls
% ------------------------------------------------------------------------
% The EFGM solver needs extra settings that do not appear in standard FEM:
%   - supportFactor controls the MLS support size relative to the nodal
%     spacing h. Larger support improves smoothness/conditioning but
%     increases nonlocal coupling.
%   - weightShape is the truncated-Gaussian shape parameter.
%   - alphaPenaltyFactor scales the penalty parameter for PM boundary
%     enforcement relative to the stiffness matrix diagonal.
%
% These values were chosen to reproduce the scanned reference tables
% closely. If you want a different exponential weight law, the intended
% single point of modification is weight_truncated_gaussian().
par.supportFactor       = 2.25;   % Support radius for node I: d_I = factor*h.
par.weightShape         = 0.20;   % c_W parameter in the truncated Gaussian.
par.alphaPenaltyFactor  = 1.0e6;  % alpha = factor * max(diag(K)).

% Locations where steady-state temperatures will be printed in tabular form.
sampleX     = [0.4 0.5 0.6 0.7 0.8];

% Transient output times of interest. They must be exact multiples of dt.
timesWanted = [500 1000 2000 3000 5000];

% Two discretizations are tested to show mesh-density sensitivity.
nodeSets    = [11 21];

% Folder where transient comparison figures will be written as PNG files.
% Use the script location rather than the active MATLAB folder so running
% from the repository root still stores outputs inside this example folder.
scriptDir = fileparts(mfilename('fullpath'));
outputDir = fullfile(scriptDir, 'figures');
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

fprintf('1-D linear heat conduction: EFGM (LMM and PM) versus FEM\n');
fprintf('Thermal diffusivity = %.8e m^2/s\n', par.k/(par.rho*par.c));
fprintf('Note: EFGM unknowns are MLS coefficients, not interpolatory nodal temperatures.\n\n');
fprintf('PNG figures will be saved in: %s\n\n', outputDir);

% Loop over the requested nodal discretizations and repeat the full
% steady/transient comparison for each case.
for iSet = 1:numel(nodeSets)
    nNodes = nodeSets(iSet);
    fprintf('============================================================\n');
    fprintf('Number of nodes = %d\n', nNodes);
    fprintf('============================================================\n');

    % Closed-form steady solution for the constant-source, fixed-end
    % boundary-value problem. This is used only as a pointwise reference.
    Tanal = analytical_steady(sampleX, par);

    % Solve the steady problem with the two EFGM boundary-condition
    % strategies and with standard FEM.
    S_LMM = efgm_steady(par, nNodes, 'LMM');
    S_PM  = efgm_steady(par, nNodes, 'PM');
    S_FEM = fem_steady(par, nNodes);

    % EFGM coefficients are not nodal temperatures, so the temperature
    % field must be reconstructed by re-evaluating the MLS basis at the
    % query points. FEM remains interpolatory and can be sampled directly.
    TLMM = eval_efgm_field(sampleX, S_LMM.nodes, S_LMM.dmax, S_LMM.Tcoef, par);
    TPM  = eval_efgm_field(sampleX, S_PM.nodes,  S_PM.dmax,  S_PM.Tcoef,  par);
    TFEM = interp1(S_FEM.nodes, S_FEM.T, sampleX, 'linear').';

    % Print the steady comparison table requested in the benchmark.
    fprintf('%8s %14s %14s %14s %14s\n', 'x (m)', 'Analytical', 'EFGM-LMM', 'EFGM-PM', 'FEM');
    for i = 1:numel(sampleX)
        fprintf('%8.3f %14.3f %14.3f %14.3f %14.3f\n', ...
            sampleX(i), Tanal(i), TLMM(i), TPM(i), TFEM(i));
    end
    fprintf('\n');

    % Run the transient simulations and store temperature snapshots at the
    % requested output times.
    TR_LMM = efgm_transient(par, nNodes, 'LMM', timesWanted);
    TR_PM  = efgm_transient(par, nNodes, 'PM',  timesWanted);
    TR_FEM = fem_transient(par, nNodes, timesWanted);

    % Use a dense plotting grid so reconstructed fields appear smooth.
    xPlot = linspace(0, par.L, 201);

    % Produce one figure for each EFGM variant, always compared against FEM.
    plot_transient_compare(xPlot, TR_FEM, TR_LMM, timesWanted, ...
        sprintf('EFGM-LMM versus FEM (%d nodes)', nNodes), par, outputDir);

    plot_transient_compare(xPlot, TR_FEM, TR_PM, timesWanted, ...
        sprintf('EFGM-PM versus FEM (%d nodes)', nNodes), par, outputDir);
end

end

% ========================================================================
% Steady EFGM
% ========================================================================
function out = efgm_steady(par, nNodes, bcMethod)
%EFGM_STEADY Solve the steady 1-D conduction problem with EFGM.
% The meshfree assembly provides:
%   - nodes: nodal coordinates used by the MLS approximation.
%   - dmax : nodal support radii.
%   - K    : conductivity/stiffness matrix from int(k dphi/dx dphi/dx).
%   - f    : source vector from int(q phi).
%
% The mass matrix is also assembled by the common routine but is not needed
% in the steady problem, so it is discarded with "~".

[nodes, dmax, K, ~, f] = assemble_efgm_1d(par, nNodes);

% Evaluate the MLS basis at the left and right boundaries. Because EFGM is
% non-interpolatory, these vectors map the coefficient vector to the actual
% boundary temperatures:
%   T(0) = phi(0)^T * a
%   T(L) = phi(L)^T * a
[phi0, ~] = mls_shape_1d(0.0,   nodes, dmax, par);
[phiL, ~] = mls_shape_1d(par.L, nodes, dmax, par);

% Target Dirichlet values at x = 0 and x = L.
Tb = [par.TL; par.TR];

switch upper(bcMethod)
    case 'LMM'
        % Lagrange Multiplier Method (LMM):
        % Introduce two extra unknowns so the Dirichlet constraints are
        % enforced exactly through a saddle-point system.
        G = [phi0, phiL];                     % Each column is one BC equation.
        A = [K, G; G.', zeros(2,2)];         % Augmented stiffness system.
        rhs = [f; Tb];                       % Load vector + prescribed BCs.
        sol = A \ rhs;

        % The first nNodes entries are the MLS coefficients. The last two
        % entries are the Lagrange multipliers and are not used afterwards.
        Tcoef = sol(1:nNodes);

    case 'PM'
        % Penalty Method (PM):
        % Add large stiffness-like terms so deviations from the prescribed
        % boundary temperatures are heavily penalized.
        B = [phi0.'; phiL.'];                 % Constraint matrix (2 x nNodes).
        alpha = par.alphaPenaltyFactor * max(diag(K));
        Khat = K + alpha * (B.' * B);         % Penalized stiffness matrix.
        fhat = f + alpha * (B.' * Tb);        % Penalized right-hand side.
        Tcoef = Khat \ fhat;

    otherwise
        error('Unknown boundary method. Use ''LMM'' or ''PM''.');
end

% Return enough data to reconstruct the temperature field anywhere later.
out.nodes  = nodes;
out.dmax   = dmax;
out.Tcoef  = Tcoef;
out.method = ['EFGM-' upper(bcMethod)];

end

% ========================================================================
% Transient EFGM
% ========================================================================
function out = efgm_transient(par, nNodes, bcMethod, timesWanted)
%EFGM_TRANSIENT Solve the transient 1-D conduction problem with EFGM.
% The semi-discrete system has the standard form
%   M * da/dt + K * a = f
% but "a" is the vector of MLS coefficients rather than nodal
% temperatures. Boundary conditions are imposed with either LMM or PM,
% mirroring the steady solver.

% Work with a row vector so indexing into the history matrix is consistent.
timesWanted = timesWanted(:).';

% The implementation only stores solutions on exact time steps; therefore
% every requested time must coincide with an integer multiple of dt.
if any(abs(timesWanted/par.dt - round(timesWanted/par.dt)) > 1.0e-12)
    error('All requested output times must be integer multiples of dt.');
end

% Assemble the conductivity matrix K, capacity matrix M, and source vector f.
[nodes, dmax, K, M, f] = assemble_efgm_1d(par, nNodes);

% Boundary MLS shape functions used to translate the coefficient vector
% into physical boundary temperatures.
[phi0, ~] = mls_shape_1d(0.0,   nodes, dmax, par);
[phiL, ~] = mls_shape_1d(par.L, nodes, dmax, par);

Tb     = [par.TL; par.TR];      % Dirichlet data.
theta  = par.theta;             % Theta-method parameter.
dt     = par.dt;                % Time-step size.
nSteps = round(max(timesWanted)/dt);

% Initial coefficient vector.
% With a linear basis, a constant temperature field is represented exactly
% by constant coefficients, so a uniform initial temperature is easy to
% initialize in coefficient form.
Tcoef = par.Tinit * ones(nNodes,1);

% History matrix: one stored coefficient vector for each requested time.
TcoefHist = zeros(nNodes, numel(timesWanted));

switch upper(bcMethod)

    case 'LMM'
        % In the LMM formulation the constraints are applied directly at
        % every time step through an augmented system.
        G = [phi0, phiL];

        % Theta-method discretization of
        %   M*(a^{n+1}-a^n)/dt + theta*K*a^{n+1} + (1-theta)*K*a^n = f
        % rearranged into A*a^{n+1} = C*a^n + f.
        A = M/dt + theta*K;
        C = M/dt - (1-theta)*K;

        for step = 1:nSteps
            % Enforce the two boundary constraints exactly at t^{n+1}.
            Aug = [A, G; G.', zeros(2,2)];
            rhs = [C*Tcoef + f; Tb];
            sol = Aug \ rhs;
            Tcoef = sol(1:nNodes);

            % Save the solution only when the current step matches one of
            % the user-requested output times.
            t = step * dt;
            idx = find(abs(timesWanted - t) < 1.0e-12, 1);
            if ~isempty(idx)
                TcoefHist(:,idx) = Tcoef;
            end
        end

    case 'PM'
        % In the PM formulation the boundary conditions are embedded into a
        % modified operator and right-hand side.
        B = [phi0.'; phiL.'];
        alpha = par.alphaPenaltyFactor * max(diag(K));
        Khat  = K + alpha * (B.' * B);
        fhat  = f + alpha * (B.' * Tb);

        % Rannacher start-up:
        % Crank-Nicolson is second-order accurate but can exhibit spurious
        % start-up oscillations when the initial field and boundary data are
        % strongly incompatible. Here T(x,0)=0 while T(0,t)=100, so the
        % solution has an abrupt initial adjustment near the left boundary.
        %
        % Two half-sized backward-Euler steps provide strong damping during
        % the first full time step, after which the method switches back to
        % the requested theta-scheme (typically Crank-Nicolson).
        dtHalf = dt/2;
        A_BE   = M/dtHalf + Khat;

        t = 0.0;
        for j = 1:2
            rhs = (M/dtHalf)*Tcoef + fhat;
            Tcoef = A_BE \ rhs;
            t = t + dtHalf;
        end

        % If one of the requested times is exactly t = dt, store the
        % post-start-up solution before continuing with the standard scheme.
        idx = find(abs(timesWanted - t) < 1.0e-12, 1);
        if ~isempty(idx)
            TcoefHist(:,idx) = Tcoef;
        end

        % Standard theta-method march for the remaining full steps.
        A = M/dt + theta*Khat;
        C = M/dt - (1-theta)*Khat;

        % Start at step = 2 because the Rannacher start-up already advanced
        % the solution from t = 0 to t = dt.
        for step = 2:nSteps
            rhs = C*Tcoef + fhat;
            Tcoef = A \ rhs;

            t = step * dt;
            idx = find(abs(timesWanted - t) < 1.0e-12, 1);
            if ~isempty(idx)
                TcoefHist(:,idx) = Tcoef;
            end
        end

    otherwise
        error('Unknown boundary method. Use ''LMM'' or ''PM''.');
end

out.nodes     = nodes;
out.dmax      = dmax;
out.TcoefHist = TcoefHist;
out.times     = timesWanted;
out.method    = ['EFGM-' upper(bcMethod)];

end

% ========================================================================
% Steady FEM
% ========================================================================
function out = fem_steady(par, nNodes)
%FEM_STEADY Solve the steady problem with linear 1-D finite elements.
% This is the conventional reference discretization. Because the basis is
% interpolatory, Dirichlet conditions can be imposed directly on the first
% and last nodal unknowns.

[nodes, K, ~, f] = assemble_fem_1d(par, nNodes);
[A, b] = apply_dirichlet(K, f, [1 nNodes], [par.TL par.TR]);
T = A \ b;

out.nodes = nodes;
out.T     = T;

end

% ========================================================================
% Transient FEM
% ========================================================================
function out = fem_transient(par, nNodes, timesWanted)
%FEM_TRANSIENT Solve the transient problem with standard linear FEM.
% The time integration uses the same theta-method and time step as the EFGM
% solution so the comparison focuses on spatial approximation and BC
% treatment rather than on different time discretizations.

timesWanted = timesWanted(:).';
if any(abs(timesWanted/par.dt - round(timesWanted/par.dt)) > 1.0e-12)
    error('All requested output times must be integer multiples of dt.');
end

[nodes, K, M, f] = assemble_fem_1d(par, nNodes);

dt     = par.dt;
theta  = par.theta;
nSteps = round(max(timesWanted)/dt);

% In FEM the unknown vector is the actual nodal temperature vector.
T = par.Tinit * ones(nNodes,1);
T_hist = zeros(nNodes, numel(timesWanted));

for step = 1:nSteps
    % Unconstrained theta-method system before enforcing Dirichlet values.
    A = M/dt + theta*K;
    b = (M/dt - (1-theta)*K)*T + f;

    % Strongly impose T(0)=TL and T(L)=TR.
    [Amod, bmod] = apply_dirichlet(A, b, [1 nNodes], [par.TL par.TR]);
    T = Amod \ bmod;

    % Save only the times requested by the caller.
    t = step * dt;
    idx = find(abs(timesWanted - t) < 1.0e-12, 1);
    if ~isempty(idx)
        T_hist(:,idx) = T;
    end
end

out.nodes = nodes;
out.T     = T_hist;
out.times = timesWanted;

end

% ========================================================================
% Assemble EFGM matrices
% ========================================================================
function [nodes, dmax, K, M, f] = assemble_efgm_1d(par, nNodes)
%ASSEMBLE_EFGM_1D Build the global EFGM matrices for the 1-D bar.
% The bar is sampled by evenly spaced nodes. Background cells are taken as
% the intervals between consecutive nodes and are used only for numerical
% integration. Unlike FEM, these cells do not define piecewise shape
% functions; they only partition the domain for quadrature.

nodes = linspace(0.0, par.L, nNodes).';
h     = nodes(2) - nodes(1);

% Every node is given the same support radius because the grid is uniform.
dmax  = par.supportFactor * h * ones(nNodes,1);

K = zeros(nNodes, nNodes);
M = zeros(nNodes, nNodes);
f = zeros(nNodes, 1);

% Obtain the Gauss points and weights on the parent interval [-1,1].
[xi, w] = gauss_legendre_1d(par.nGauss);

for e = 1:(nNodes-1)
    % Current background cell [xa, xb].
    xa = nodes(e);
    xb = nodes(e+1);

    % Affine map from the parent coordinate xi in [-1,1] to the physical
    % coordinate x in [xa, xb]:
    %   x = xc + J * xi
    % where J = (xb-xa)/2 is the Jacobian and xc is the cell midpoint.
    J  = 0.5 * (xb - xa);
    xc = 0.5 * (xa + xb);

    for g = 1:par.nGauss
        x = xc + J * xi(g);

        % Evaluate meshfree shape functions and their spatial derivatives at
        % the Gauss point. Because MLS is nonlocal, each evaluation returns
        % vectors with one entry per node in the domain.
        [phi, dphi] = mls_shape_1d(x, nodes, dmax, par);

        % Add the Gauss-point contribution directly to the global matrices.
        % In 1-D:
        %   K += int k * dphi/dx * dphi/dx^T
        %   M += int rho*c * phi * phi^T
        %   f += int q * phi
        K = K + par.k         * (dphi * dphi.') * J * w(g);
        M = M + par.rho*par.c * (phi  * phi.')  * J * w(g);
        f = f + par.qvol      *  phi            * J * w(g);
    end
end

end

% ========================================================================
% Assemble FEM matrices (linear 2-node elements)
% ========================================================================
function [nodes, K, M, f] = assemble_fem_1d(par, nNodes)
%ASSEMBLE_FEM_1D Build the standard linear-FEM matrices for the same bar.
% Because the mesh is uniform, each element has the same local matrices.

nodes = linspace(0.0, par.L, nNodes).';
h     = nodes(2) - nodes(1);

% Standard 1-D two-node element matrices for:
%   - conductivity term  int k dN/dx dN/dx
%   - capacity term      int rho*c N^T N
%   - constant source    int q N
Ke = (par.k / h) * [1 -1; -1 1];
Me = (par.rho * par.c * h / 6.0) * [2 1; 1 2];
fe = (par.qvol * h / 2.0) * [1; 1];

K = zeros(nNodes, nNodes);
M = zeros(nNodes, nNodes);
f = zeros(nNodes, 1);

for e = 1:(nNodes-1)
    % Connectivity for the current 2-node element.
    idx = [e, e+1];

    % Standard finite-element assembly into the global arrays.
    K(idx,idx) = K(idx,idx) + Ke;
    M(idx,idx) = M(idx,idx) + Me;
    f(idx)     = f(idx)     + fe;
end

end

% ========================================================================
% Evaluate EFGM field at arbitrary locations
% ========================================================================
function Tq = eval_efgm_field(xq, nodes, dmax, Tcoef, par)
%EVAL_EFGM_FIELD Reconstruct the physical temperature field from MLS coefficients.
% Since the unknown vector in EFGM stores coefficients rather than nodal
% temperatures, every field evaluation requires a fresh MLS basis
% computation at the query location.

xq = xq(:);
Tq = zeros(numel(xq),1);

for i = 1:numel(xq)
    [phi, ~] = mls_shape_1d(xq(i), nodes, dmax, par);
    Tq(i) = phi.' * Tcoef;
end

end

% ========================================================================
% MLS shape functions and derivatives in 1D
% Linear basis p = [1; x]
% ========================================================================
function [phi, dphi] = mls_shape_1d(x, nodes, dmax, par)
%MLS_SHAPE_1D Evaluate 1-D MLS shape functions and their x-derivatives.
% The MLS approximation uses the linear basis
%   p(x) = [1; x]
% and a truncated Gaussian weight with compact support. For a point x, the
% approximation is constructed from the moment matrix
%   A(x) = sum_I w_I(x) p_I p_I^T
% and the weighted basis terms
%   B_I(x) = w_I(x) p_I,
% where p_I = [1; x_I].
%
% The resulting shape functions satisfy
%   T^h(x) = sum_I phi_I(x) * a_I
% where a_I are MLS coefficients, not nodal temperatures.

n = numel(nodes);

% Basis evaluated at the query point and its derivative with respect to x.
p  = [1.0; x];
dp = [0.0; 1.0];

% Initialize the MLS moment matrix A and its derivative dA/dx.
A  = zeros(2,2);
dA = zeros(2,2);

% B stores all weighted nodal basis vectors B_I, one column per node.
% dB stores their spatial derivatives.
B  = zeros(2,n);
dB = zeros(2,n);

for I = 1:n
    % Weight contribution of node I at the query point.
    [wI, dwI] = weight_truncated_gaussian(x, nodes(I), dmax(I), par.weightShape);

    % Basis vector evaluated at the nodal coordinate x_I.
    pI = [1.0; nodes(I)];

    % Assemble A(x) = sum w_I p_I p_I^T and dA/dx accordingly.
    A  = A  + wI  * (pI * pI.');
    dA = dA + dwI * (pI * pI.');

    % Store the per-node weighted basis columns used later in phi_I(x).
    B(:,I)  = wI  * pI;
    dB(:,I) = dwI * pI;
end

% Poor conditioning means the chosen support radius is too small or the
% query point does not "see" enough nodes to build a stable MLS fit.
if rcond(A) < 1.0e-12
    error('MLS moment matrix is ill-conditioned at x = %.6g. Increase supportFactor.', x);
end

% The derivative of A^{-1}(x) is
%   d(A^{-1})/dx = -A^{-1} (dA/dx) A^{-1}
% which follows from differentiating A*A^{-1} = I.  Backslash solves avoid
% forming inv(A) explicitly.
AinvB = A \ B;
dAinvB = -(A \ (dA * AinvB));
AinvDB = A \ dB;

phi = (p.' * AinvB).';
dphi = (dp.' * AinvB + p.' * dAinvB + p.' * AinvDB).';

end

% ========================================================================
% Truncated Gaussian weight (Gaussian-type exponential weight)
% ========================================================================
function [w, dw_dx] = weight_truncated_gaussian(x, xI, dmax, cW)
%WEIGHT_TRUNCATED_GAUSSIAN Compactly supported Gaussian-type weight function.
% The normalized distance from node I is
%   r = |x - x_I| / dmax
% so the support ends at r = 1. Outside that support, the weight and its
% derivative are exactly zero.

r = abs(x - xI) / dmax;

if r >= 1.0
    w = 0.0;
    dw_dx = 0.0;
    return;
end

% E is the Gaussian value at the support boundary. Subtracting E and
% dividing by (1-E) shifts/scales the function so that:
%   - w = 1 at r = 0
%   - w = 0 at r = 1
E = exp(-(1.0/cW)^2);
w = (exp(-(r/cW)^2) - E) / (1.0 - E);

% At x = x_I the derivative is zero by symmetry, and we set it explicitly
% to avoid numerical issues from sign(0).
if abs(x - xI) < 1.0e-14
    dw_dx = 0.0;
else
    % Chain rule:
    %   dw/dx = (dw/dr) * (dr/dx)
    dr_dx = sign(x - xI) / dmax;
    dw_dr = (-2.0 * r / cW^2) * exp(-(r/cW)^2) / (1.0 - E);
    dw_dx = dw_dr * dr_dx;
end

end

% ========================================================================
% Gauss-Legendre quadrature on [-1, 1]
% ========================================================================
function [xi, w] = gauss_legendre_1d(nGauss)
%GAUSS_LEGENDRE_1D Return abscissae and weights for small 1-D Gauss rules.
% The points are tabulated explicitly because only low-order rules are
% needed for this demonstration code.

switch nGauss
    case 1
        xi = 0.0;
        w  = 2.0;

    case 2
        xi = [-1; 1] / sqrt(3);
        w  = [1; 1];

    case 3
        xi = [-sqrt(3/5); 0; sqrt(3/5)];
        w  = [5/9; 8/9; 5/9];

    case 4
        xi = [-0.861136311594053;
              -0.339981043584856;
               0.339981043584856;
               0.861136311594053];

        w  = [0.347854845137454;
              0.652145154862546;
              0.652145154862546;
              0.347854845137454];

    otherwise
        error('Only 1-, 2-, 3-, and 4-point Gauss rules are implemented.');
end

end

% ========================================================================
% Strong imposition of Dirichlet BCs for FEM
% ========================================================================
function [Amod, bmod] = apply_dirichlet(A, b, dofs, values)
%APPLY_DIRICHLET Strongly impose prescribed values on selected FEM dofs.
% The modification follows the standard elimination-style approach:
%   1. Shift the right-hand side by the known column contributions.
%   2. Zero the constrained rows and columns.
%   3. Put ones on the constrained diagonal entries.
%   4. Insert the prescribed values into the load vector.

Amod = A;
bmod = b;

dofs   = dofs(:);
values = values(:);

% Remove the influence of the known dofs from the unconstrained equations.
for i = 1:numel(dofs)
    bmod = bmod - Amod(:,dofs(i)) * values(i);
end

% Clear the constrained rows/columns before inserting identity rows.
Amod(dofs,:) = 0.0;
Amod(:,dofs) = 0.0;

for i = 1:numel(dofs)
    Amod(dofs(i), dofs(i)) = 1.0;
    bmod(dofs(i)) = values(i);
end

end

% ========================================================================
% Analytical steady-state solution
% ========================================================================
function T = analytical_steady(x, par)
%ANALYTICAL_STEADY Closed-form solution for the steady benchmark problem.
% For
%   -k d^2T/dx^2 = qvol
% with
%   T(0) = TL,  T(L) = TR,
% the solution is the sum of:
%   - a linear term satisfying the end temperatures, and
%   - a quadratic correction generated by the uniform heat source.

x = x(:);
T = par.TL ...
  + ((par.TR - par.TL)/par.L) * x ...
  + (par.qvol / (2.0 * par.k)) .* x .* (par.L - x);

end

% ========================================================================
% Analytical transient solution
% ========================================================================
function T = analytical_transient(x, t, par)
%ANALYTICAL_TRANSIENT Closed-form transient solution for the benchmark problem.
% The solution is decomposed as
%   T(x,t) = T_steady(x) + u(x,t)
% where u satisfies the homogeneous diffusion equation with zero Dirichlet
% boundary conditions. For the present benchmark, the initial temperature is
% spatially uniform, so the transient correction can be written as a sine
% series with analytically derived Fourier coefficients.

x = x(:);
T = analytical_steady(x, par);

% Nothing else is needed at t = 0 because the exponential factors would be
% one and the series would have to recover the discontinuous boundary jump.
% The demo requests strictly positive times, but this guard keeps the helper
% well-defined.
if t <= 0.0
    T(:) = par.Tinit;
    return;
end

alpha = par.k / (par.rho * par.c);
n = (1:par.nSeries).';
lambda = n * pi / par.L;
s = (-1).^n;

% Fourier coefficients of u(x,0) = Tinit - T_steady(x).
% The closed-form expression below comes from integrating the uniform
% initial field minus the quadratic steady-state profile against
% sin(n*pi*x/L) over the interval [0,L].
bn = 2.0 ./ (n*pi) .* (par.Tinit - par.TL + s .* (par.TR - par.Tinit)) ...
   + 2.0 * par.qvol * par.L^2 ./ (par.k * (n*pi).^3) .* (s - 1.0);

% Evaluate the decaying sine series at time t.
decay = exp(-alpha * lambda.^2 * t);
sineMatrix = sin(lambda * x.');
u = sineMatrix.' * (bn .* decay);

T = T + u;

end

% ========================================================================
% Plot FEM versus EFGM transient fields
% ========================================================================
function plot_transient_compare(xPlot, fem, efgm, timesWanted, figTitle, par, outputDir)
%PLOT_TRANSIENT_COMPARE Overlay FEM and EFGM temperature profiles in time.
% FEM values are linearly interpolated from nodal temperatures, while EFGM
% values are reconstructed from stored MLS coefficient vectors. The
% analytical transient solution is added as a third reference on every
% curve set, and the figure is exported to a PNG file so the demo leaves
% behind reproducible visual output.

hFig = figure('Name', figTitle, 'Color', 'w');
hold on; box on; grid on;
colors = lines(numel(timesWanted));

for i = 1:numel(timesWanted)
    % Reconstruct both methods on the same plotting grid for a fair visual
    % comparison at the current time snapshot.
    Ta = analytical_transient(xPlot, timesWanted(i), par);
    Tf = interp1(fem.nodes, fem.T(:,i), xPlot, 'linear');
    Te = eval_efgm_field(xPlot, efgm.nodes, efgm.dmax, efgm.TcoefHist(:,i), par);
    curveColor = colors(i,:);

    plot(xPlot/par.L, Ta, '-.', 'Color', curveColor, 'LineWidth', 1.60, ...
        'DisplayName', sprintf('Analytical, t = %d s', timesWanted(i)));

    plot(xPlot/par.L, Tf, '-', 'Color', curveColor, 'LineWidth', 1.25, ...
        'DisplayName', sprintf('FEM, t = %d s', timesWanted(i)));

    plot(xPlot/par.L, Te, '--', 'Color', curveColor, 'LineWidth', 1.10, ...
        'DisplayName', sprintf('%s, t = %d s', efgm.method, timesWanted(i)));
end

% Normalize x by the bar length so plots remain comparable if L changes.
xlabel('x/L');
ylabel('Temperature (^oC)');
title(figTitle);
legend('Location', 'best');
set(gca, 'FontSize', 11);

% Save a PNG copy with a filename derived from the figure title.
pngPath = fullfile(outputDir, ['heat_transfer_1d_linear_' sanitize_filename(figTitle) '.png']);
exportgraphics(hFig, pngPath, 'Resolution', 200);
fprintf('Saved figure: %s\n', pngPath);

end

% ========================================================================
% Convert a figure title into a safe file name
% ========================================================================
function safeName = sanitize_filename(rawName)
%SANITIZE_FILENAME Replace characters that are awkward or invalid in file names.
% This keeps saved figure names portable across common filesystems.

safeName = lower(regexprep(rawName, '[^a-zA-Z0-9]+', '_'));
safeName = regexprep(safeName, '(^_+|_+$)', '');

end

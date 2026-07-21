function heat_transfer_1d_nonlinear
clc;
close all;

scriptDir = fileparts(mfilename('fullpath'));
figureDir = fullfile(scriptDir,'figures');
if ~exist(figureDir,'dir')
    mkdir(figureDir);
end

%% ------------------------------------------------------------
%  Model data interpreted from the scanned chapter
%  ------------------------------------------------------------
par.L      = 1.0;        % m
par.k0     = 386.0;      % W/(m*C)
par.beta1  = 1.0e-4;     % 1/C
par.C0     = 383.1;      % J/(kg*C)
par.beta2  = 1.0e-4;     % 1/C
par.rho0   = 8954.0;     % kg/m^3
par.beta3  = 1.0e-6;     % 1/C   (interpreted from the scan)
par.Qdot   = 1.0e6;      % W/m^3
par.TL     = 0.0;        % C
par.TR     = 0.0;        % C
par.Tinit  = 100.0;      % C
par.dt     = 50.0;       % s
par.tPlot  = [250 500 1000 2000 5000];

%% ------------------------------------------------------------
%  EFGM controls
%  ------------------------------------------------------------
cfg.support = 2.2;       % dI = support * local nodal spacing
cfg.weightC = 0.2;       % compact exponential weight parameter
cfg.nGauss  = 4;         % 4-point Gauss, as in the chapter
cfg.alpha   = 1.0e10;    % penalty factor
cfg.maxIter = 100;       % Picard iterations for steady solve
cfg.tol     = 1.0e-10;
cfg.relax   = 1.0;       % under-relaxation for steady solve

nList = [21 41];

for iCase = 1:numel(nList)

    nNodes = nList(iCase);
    xNodes = linspace(0.0, par.L, nNodes).';

    fprintf('\n====================================================\n');
    fprintf('Results for %d nodes\n', nNodes);
    fprintf('====================================================\n');

    %% ---------------- Steady state ----------------
    TssLMM_coef = solveEFGMsteady(xNodes, par, cfg, 'lagrange');
    TssPM_coef  = solveEFGMsteady(xNodes, par, cfg, 'penalty');
    TssFEM      = solveFEMsteady(xNodes, par, cfg);

    xEval       = linspace(0.0, par.L, 401).';
    Tana        = analyticalSteady(xEval, par);
    TssLMM      = evalEFGMField(xEval, xNodes, TssLMM_coef, cfg);
    TssPM       = evalEFGMField(xEval, xNodes, TssPM_coef,  cfg);
    TssFEMplot  = interp1(xNodes, TssFEM, xEval, 'linear');

    printSteadyTable(xNodes, TssLMM_coef, TssPM_coef, TssFEM, par, cfg);

    fig = figure('Name', sprintf('Steady state - %d nodes', nNodes), 'Color', 'w');
    plot(xEval/par.L, Tana, 'k-',  'LineWidth', 1.6); hold on;
    plot(xEval/par.L, TssLMM, 'b--', 'LineWidth', 1.2);
    plot(xEval/par.L, TssPM,  'r-.', 'LineWidth', 1.2);
    plot(xEval/par.L, TssFEMplot, 'g:', 'LineWidth', 1.4);
    xlabel('x/L');
    ylabel('Temperature, T [C]');
    title(sprintf('Steady-state nonlinear heat conduction, %d nodes', nNodes));
    legend('Analytical', 'EFGM-LMM', 'EFGM-PM', 'FEM', 'Location', 'best');
    grid on;
    box on;
    save_png(fig,figureDir,sprintf('heat_transfer_1d_nonlinear_steady_%d_nodes.png',nNodes));

    %% ---------------- Transient ----------------
    tEnd = max(par.tPlot);

    [time, THLMM] = solveEFGMTransient(xNodes, par, cfg, 'lagrange', tEnd);
    [~,    THPM ] = solveEFGMTransient(xNodes, par, cfg, 'penalty',  tEnd);
    [~,    THFEM] = solveFEMTransient(xNodes, par, cfg, tEnd);

    fig = figure('Name', sprintf('Transient LMM - %d nodes', nNodes), 'Color', 'w');
    hold on;
    for k = 1:numel(par.tPlot)
        idx = find(abs(time - par.tPlot(k)) < 1.0e-12, 1);
        Te  = evalEFGMField(xEval, xNodes, THLMM(:, idx), cfg);
        Tf  = interp1(xNodes, THFEM(:, idx), xEval, 'linear');
        plot(xEval/par.L, Te, 'LineWidth', 1.2);
        plot(xEval/par.L, Tf, '--', 'LineWidth', 1.0);
    end
    xlabel('x/L');
    ylabel('Temperature, T [C]');
    title(sprintf('Transient response: EFGM-LMM vs FEM, %d nodes', nNodes));
    legend('LMM 250 s','FEM 250 s', ...
           'LMM 500 s','FEM 500 s', ...
           'LMM 1000 s','FEM 1000 s', ...
           'LMM 2000 s','FEM 2000 s', ...
           'LMM 5000 s','FEM 5000 s', ...
           'Location','eastoutside');
    grid on;
    box on;
    save_png(fig,figureDir,sprintf('heat_transfer_1d_nonlinear_transient_lmm_%d_nodes.png',nNodes));

    fig = figure('Name', sprintf('Transient PM - %d nodes', nNodes), 'Color', 'w');
    hold on;
    for k = 1:numel(par.tPlot)
        idx = find(abs(time - par.tPlot(k)) < 1.0e-12, 1);
        Te  = evalEFGMField(xEval, xNodes, THPM(:, idx), cfg);
        Tf  = interp1(xNodes, THFEM(:, idx), xEval, 'linear');
        plot(xEval/par.L, Te, 'LineWidth', 1.2);
        plot(xEval/par.L, Tf, '--', 'LineWidth', 1.0);
    end
    xlabel('x/L');
    ylabel('Temperature, T [C]');
    title(sprintf('Transient response: EFGM-PM vs FEM, %d nodes', nNodes));
    legend('PM 250 s','FEM 250 s', ...
           'PM 500 s','FEM 500 s', ...
           'PM 1000 s','FEM 1000 s', ...
           'PM 2000 s','FEM 2000 s', ...
           'PM 5000 s','FEM 5000 s', ...
           'Location','eastoutside');
    grid on;
    box on;
    save_png(fig,figureDir,sprintf('heat_transfer_1d_nonlinear_transient_pm_%d_nodes.png',nNodes));

end

end

%% ============================================================
function save_png(fig,figureDir,fileName)
drawnow;
target = fullfile(figureDir,fileName);
if exist('exportgraphics','file') == 2
    exportgraphics(fig,target,'Resolution',300);
else
    print(fig,target,'-dpng','-r300');
end
end

function Tcoef = solveEFGMsteady(xNodes, par, cfg, bcMethod)

n     = numel(xNodes);
Tcoef = par.Tinit * ones(n,1);
g     = [par.TL; par.TR];

for iter = 1:cfg.maxIter

    [K, ~, f, C] = assembleEFGM(xNodes, Tcoef, par, cfg);

    switch lower(bcMethod)
        case 'penalty'
            A    = K + cfg.alpha * (C.' * C);
            rhs  = f + cfg.alpha * (C.' * g);
            Tnew = A \ rhs;

        case 'lagrange'
            A    = [K, C.'; C, zeros(2,2)];
            rhs  = [f; g];
            sol  = A \ rhs;
            Tnew = sol(1:n);

        otherwise
            error('Unknown boundary enforcement method: %s', bcMethod);
    end

    Ttrial = cfg.relax * Tnew + (1.0 - cfg.relax) * Tcoef;
    relErr = norm(Ttrial - Tcoef, inf) / max(1.0, norm(Ttrial, inf));
    Tcoef  = Ttrial;

    if relErr < cfg.tol
        return;
    end
end

warning('solveEFGMsteady:NoConvergence', ...
    'Steady EFGM did not satisfy the tolerance in %d iterations.', cfg.maxIter);

end

%% ============================================================
function [time, Thist] = solveEFGMTransient(xNodes, par, cfg, bcMethod, tEnd)

n      = numel(xNodes);
nSteps = round(tEnd / par.dt);
time   = (0:nSteps).' * par.dt;
Thist  = zeros(n, nSteps+1);

Tcoef      = par.Tinit * ones(n,1);   % uniform initial field
Thist(:,1) = Tcoef;

dmax = supportRadius(xNodes, cfg.support);
[N0, ~] = mlsShape1D(xNodes(1),   xNodes, dmax, cfg.weightC);
[NL, ~] = mlsShape1D(xNodes(end), xNodes, dmax, cfg.weightC);
C = [N0; NL];
g = [par.TL; par.TR];

for step = 1:nSteps

    [K, M, f, ~] = assembleEFGM(xNodes, Tcoef, par, cfg);

    A0  = M / par.dt + K;
    rhs = (M / par.dt) * Tcoef + f;

    switch lower(bcMethod)
        case 'penalty'
            A     = A0 + cfg.alpha * (C.' * C);
            b     = rhs + cfg.alpha * (C.' * g);
            Tcoef = A \ b;

        case 'lagrange'
            A     = [A0, C.'; C, zeros(2,2)];
            b     = [rhs; g];
            sol   = A \ b;
            Tcoef = sol(1:n);

        otherwise
            error('Unknown boundary enforcement method: %s', bcMethod);
    end

    Thist(:, step+1) = Tcoef;
end

end

%% ============================================================
function [K, M, f, C] = assembleEFGM(xNodes, Tref, par, cfg)

n = numel(xNodes);
if n < 2
    error('assembleEFGM:NeedAtLeastTwoNodes', ...
        'At least two nodes are required.');
end

if cfg.support <= 2.0
    warning('assembleEFGM:SmallSupport', ...
        'cfg.support <= 2 may cause singular MLS matrices near boundaries.');
end

[gp, gw] = gaussRule(cfg.nGauss);
dmax     = supportRadius(xNodes, cfg.support);

K = zeros(n,n);
M = zeros(n,n);
f = zeros(n,1);

for e = 1:(n-1)

    xa = xNodes(e);
    xb = xNodes(e+1);
    J  = 0.5 * (xb - xa);
    xc = 0.5 * (xa + xb);

    for ig = 1:numel(gp)

        xg = xc + J * gp(ig);

        [N, dNdx] = mlsShape1D(xg, xNodes, dmax, cfg.weightC);

        Tgp   = N * Tref;
        kappa = kLaw(Tgp, par);
        rhoc  = rhoLaw(Tgp, par) * cLaw(Tgp, par);

        K = K + (dNdx.' * dNdx) * kappa * J * gw(ig);
        M = M + (N.'    * N   ) * rhoc  * J * gw(ig);
        f = f + N.' * (par.Qdot * J * gw(ig));
    end
end

[N0, ~] = mlsShape1D(xNodes(1),   xNodes, dmax, cfg.weightC);
[NL, ~] = mlsShape1D(xNodes(end), xNodes, dmax, cfg.weightC);
C = [N0; NL];

end

%% ============================================================
function T = solveFEMsteady(xNodes, par, cfg)

n      = numel(xNodes);
T      = par.Tinit * ones(n,1);
fixDof = [1; n];
fixVal = [par.TL; par.TR];

for iter = 1:cfg.maxIter

    [K, ~, f] = assembleFEM(xNodes, T, par, cfg);
    Tnew      = applyDirichlet(K, f, fixDof, fixVal);

    relErr = norm(Tnew - T, inf) / max(1.0, norm(Tnew, inf));
    T      = Tnew;

    if relErr < cfg.tol
        return;
    end
end

warning('solveFEMsteady:NoConvergence', ...
    'Steady FEM did not satisfy the tolerance in %d iterations.', cfg.maxIter);

end

%% ============================================================
function [time, Thist] = solveFEMTransient(xNodes, par, cfg, tEnd)

n      = numel(xNodes);
nSteps = round(tEnd / par.dt);
time   = (0:nSteps).' * par.dt;
Thist  = zeros(n, nSteps+1);

T          = par.Tinit * ones(n,1);   % uniform initial field
Thist(:,1) = T;

fixDof = [1; n];
fixVal = [par.TL; par.TR];

for step = 1:nSteps

    [K, M, f] = assembleFEM(xNodes, T, par, cfg);

    A = M / par.dt + K;
    b = (M / par.dt) * T + f;

    T = applyDirichlet(A, b, fixDof, fixVal);
    Thist(:, step+1) = T;
end

end

%% ============================================================
function [K, M, f] = assembleFEM(xNodes, Tref, par, cfg)

n = numel(xNodes);
[gp, gw] = gaussRule(cfg.nGauss);

K = zeros(n,n);
M = zeros(n,n);
f = zeros(n,1);

for e = 1:(n-1)

    idx = [e, e+1];
    xe  = xNodes(idx);

    Ke = zeros(2,2);
    Me = zeros(2,2);
    fe = zeros(2,1);

    for ig = 1:numel(gp)

        xi   = gp(ig);
        wgt  = gw(ig);
        N    = [(1.0 - xi)/2.0, (1.0 + xi)/2.0];
        dNdxi = [-0.5, 0.5];
        J    = 0.5 * (xe(2) - xe(1));
        dNdx = dNdxi / J;

        Tgp   = N * Tref(idx);
        kappa = kLaw(Tgp, par);
        rhoc  = rhoLaw(Tgp, par) * cLaw(Tgp, par);

        Ke = Ke + (dNdx.' * dNdx) * kappa * J * wgt;
        Me = Me + (N.'    * N   ) * rhoc  * J * wgt;
        fe = fe + N.' * (par.Qdot * J * wgt);
    end

    K(idx,idx) = K(idx,idx) + Ke;
    M(idx,idx) = M(idx,idx) + Me;
    f(idx)     = f(idx)     + fe;
end

end

%% ============================================================
function T = evalEFGMField(xEval, xNodes, Tcoef, cfg)

dmax = supportRadius(xNodes, cfg.support);
T    = zeros(numel(xEval),1);

for i = 1:numel(xEval)
    [N, ~] = mlsShape1D(xEval(i), xNodes, dmax, cfg.weightC);
    T(i) = N * Tcoef;
end

end

%% ============================================================
function [N, dNdx] = mlsShape1D(x, xNodes, dmax, weightC)

n = numel(xNodes);

P    = [ones(n,1), xNodes(:)];
p    = [1.0; x];
dpdx = [0.0; 1.0];

A    = zeros(2,2);
dAdx = zeros(2,2);

w    = zeros(n,1);
dwdx = zeros(n,1);

for i = 1:n

    r = abs(x - xNodes(i)) / dmax(i);
    [w(i), dwdR] = compactExpWeight(r, weightC);

    if abs(x - xNodes(i)) < 1.0e-14
        drdx = 0.0;
    else
        drdx = sign(x - xNodes(i)) / dmax(i);
    end

    dwdx(i) = dwdR * drdx;

    Pi   = P(i,:).';
    A    = A    + w(i)    * (Pi * Pi.');
    dAdx = dAdx + dwdx(i) * (Pi * Pi.');
end

if rcond(A) < 1.0e-14
    error('mlsShape1D:SingularMomentMatrix', ...
          ['MLS moment matrix is singular or ill-conditioned. ', ...
           'Increase cfg.support or adjust cfg.weightC.']);
end

N    = zeros(1,n);
dNdx = zeros(1,n);

for i = 1:n

    Pi    = P(i,:).';
    Bi    = w(i)    * Pi;
    dBidx = dwdx(i) * Pi;
    AinvBi = A \ Bi;
    dAinvBi = -(A \ (dAdx * AinvBi));
    AinvDbi = A \ dBidx;

    N(i)    = p.' * AinvBi;
    dNdx(i) = dpdx.' * AinvBi + p.' * (dAinvBi + AinvDbi);
end

end

%% ============================================================
function [w, dwdR] = compactExpWeight(r, c)

if r >= 1.0
    w    = 0.0;
    dwdR = 0.0;
    return;
end

den  = 1.0 - exp(-(1.0 / c)^2);
w    = (exp(-(r / c)^2) - exp(-(1.0 / c)^2)) / den;
dwdR = (-(2.0 * r / c^2) * exp(-(r / c)^2)) / den;

end

%% ============================================================
function [gp, gw] = gaussRule(nGauss)

switch nGauss
    case 2
        gp = [-0.577350269189626;  0.577350269189626];
        gw = [ 1.0;                1.0];

    case 4
        gp = [-0.861136311594053; -0.339981043584856; ...
               0.339981043584856;  0.861136311594053];
        gw = [ 0.347854845137454;  0.652145154862546; ...
               0.652145154862546;  0.347854845137454];

    otherwise
        error('Only 2-point and 4-point Gauss rules are implemented.');
end

end

%% ============================================================
function dmax = supportRadius(xNodes, supportScale)

n = numel(xNodes);
if n < 2
    error('At least two nodes are required.');
end

h = zeros(n,1);
h(1)   = xNodes(2)   - xNodes(1);
h(end) = xNodes(end) - xNodes(end-1);

for i = 2:(n-1)
    h(i) = max(xNodes(i) - xNodes(i-1), xNodes(i+1) - xNodes(i));
end

dmax = supportScale * h;

end

%% ============================================================
function T = applyDirichlet(A, b, fixDof, fixVal)

n = size(A,1);
if size(A,1) ~= size(A,2)
    error('A must be square.');
end

isFixed = false(n,1);
isFixed(fixDof) = true;
freeDof = find(~isFixed);

T = zeros(n,1);
T(fixDof) = fixVal;

rhs = b(freeDof) - A(freeDof, fixDof) * T(fixDof);
T(freeDof) = A(freeDof, freeDof) \ rhs;

end

%% ============================================================
function T = analyticalSteady(x, par)

if abs(par.beta1) < 1.0e-16
    % Linear conductivity limit
    T = par.TL + (par.TR - par.TL) * x / par.L + ...
        (par.Qdot / (2.0 * par.k0)) * x .* (par.L - x);
    return;
end

PsiL = par.TL + 0.5 * par.beta1 * par.TL^2;
PsiR = par.TR + 0.5 * par.beta1 * par.TR^2;

C2 = PsiL;
C1 = (PsiR - PsiL + par.Qdot * par.L^2 / (2.0 * par.k0)) / par.L;

psi  = -(par.Qdot / (2.0 * par.k0)) * x.^2 + C1 * x + C2;
disc = 1.0 + 2.0 * par.beta1 * psi;

if any(disc < 0.0)
    error('analyticalSteady:NegativeDiscriminant', ...
        'Negative discriminant in analytical solution.');
end

T = (-1.0 + sqrt(disc)) / par.beta1;

end

%% ============================================================
function k = kLaw(T, par)
k = par.k0 * (1.0 + par.beta1 * T);
end

%% ============================================================
function c = cLaw(T, par)
c = par.C0 * (1.0 + par.beta2 * T);
end

%% ============================================================
function rho = rhoLaw(T, par)
rho = par.rho0 * (1.0 - par.beta3 * T);
end

%% ============================================================
function printSteadyTable(xNodes, TcoefLMM, TcoefPM, T_FEM, par, cfg)

xCheck = (0.1:0.1:0.5).';

T_LMM = evalEFGMField(xCheck, xNodes, TcoefLMM, cfg);
T_PM  = evalEFGMField(xCheck, xNodes, TcoefPM,  cfg);
T_FEM = interp1(xNodes, T_FEM, xCheck, 'linear');
T_ANA = analyticalSteady(xCheck, par);

Err_LMM = 100.0 * abs(T_LMM - T_ANA) ./ abs(T_ANA);
Err_PM  = 100.0 * abs(T_PM  - T_ANA) ./ abs(T_ANA);
Err_FEM = 100.0 * abs(T_FEM - T_ANA) ./ abs(T_ANA);

Tbl = table(xCheck, T_LMM, Err_LMM, T_PM, Err_PM, T_FEM, Err_FEM, T_ANA, ...
    'VariableNames', {'x_m', ...
                      'T_LMM_C', 'Err_LMM_pct', ...
                      'T_PM_C',  'Err_PM_pct', ...
                      'T_FEM_C', 'Err_FEM_pct', ...
                      'T_Analytical_C'});

disp(Tbl);

end

function heat_transfer_2d_linear
%HEAT_TRANSFER_2D_LINEAR Solve a 2-D linear heat-transfer benchmark.
% Reconstructed from the scanned chapter. The implementation uses an
% MLS-based element-free Galerkin method on a structured background grid and
% compares two Dirichlet boundary-enforcement variants:
%   1. Lagrange multiplier method (LMM).
%   2. Penalty method (PM).
%
% The physical problem is a square plate with prescribed temperature on the
% left boundary, insulation on the bottom boundary, and convection on the
% right and top boundaries. Both steady-state and Crank-Nicolson transient
% responses are computed and plotted.

clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
figureDir = fullfile(scriptDir,'figures');
addpath(fullfile(fileparts(scriptDir),'Common_HeatTransfer'));
if ~exist(figureDir,'dir')
    mkdir(figureDir);
end

%% Parameters
p.L       = 1.0;
p.W       = 1.0;
p.k       = 386.0;      % W/(m*degC)
p.cp      = 383.1;      % J/(kg*degC)
p.rho     = 8945.0;     % kg/m^3
p.Q       = 0.0;        % W/m^3
p.h       = 200.0;      % W/(m^2*degC)
p.Tinf    = 20.0;       % degC
p.Ti      = 50.0;       % degC
p.T1      = 200.0;      % degC (inferred from the scan; this reproduces the tables)
p.dt      = 50.0;       % s
p.tEnd    = 5000.0;     % s
p.alpha   = 0.5;        % Crank-Nicolson
p.penalty = 1e10;       % penalty parameter for PM

%% EFGM controls
cfg.supportScale = 4.0;       % support width = supportScale * nodal spacing
cfg.nGaussDomain = 3;         % tensor-product Gauss points per background cell
cfg.nGaussBoundary = 4;       % Gauss points per boundary edge
cfg.penaltyScale = 1.0e8;     % PM alpha = scale * max(diag(K))

% 81 nodes = 9x9, 289 nodes = 17x17
nodeSets = [9, 17];

%% Solve all cases
results = struct();
for icase = 1:numel(nodeSets)
    nSide = nodeSets(icase);
    results.LMM{icase} = solveHeat2D(nSide, nSide, p, cfg, 'LMM');
    results.PM{icase}  = solveHeat2D(nSide, nSide, p, cfg, 'PM');
end

%% Print steady-state temperatures at selected points
samplePts = [0.25 1.00;
             0.25 0.50;
             0.25 0.25;
             0.50 1.00;
             0.50 0.50;
             0.50 0.25;
             1.00 1.00;
             1.00 0.50;
             1.00 0.25];

disp('Steady-state temperatures: LMM, 81 nodes');
printSampleTable(results.LMM{1}, samplePts);

disp('Steady-state temperatures: PM, 81 nodes');
printSampleTable(results.PM{1}, samplePts);

disp('Steady-state temperatures: LMM, 289 nodes');
printSampleTable(results.LMM{2}, samplePts);

disp('Steady-state temperatures: PM, 289 nodes');
printSampleTable(results.PM{2}, samplePts);

%% Plot transient vertical profiles, matching the scanned figures
timesToPlot = [500 1000 2000 3000 5000];
xLines = [0.25 0.50 1.00];

for ix = 1:numel(xLines)
    plotVerticalProfile(results.LMM{1}, xLines(ix), timesToPlot, ...
        sprintf('LMM, 81 nodes, x/L = %.2f', xLines(ix)), figureDir);

    plotVerticalProfile(results.LMM{2}, xLines(ix), timesToPlot, ...
        sprintf('LMM, 289 nodes, x/L = %.2f', xLines(ix)), figureDir);

    plotVerticalProfile(results.PM{1}, xLines(ix), timesToPlot, ...
        sprintf('PM, 81 nodes, x/L = %.2f', xLines(ix)), figureDir);

    plotVerticalProfile(results.PM{2}, xLines(ix), timesToPlot, ...
        sprintf('PM, 289 nodes, x/L = %.2f', xLines(ix)), figureDir);
end

end

%% ====================== LOCAL FUNCTIONS ======================

function result = solveHeat2D(nx, ny, p, cfg, method)
    [nodes, elems] = createStructuredMesh(p.L, p.W, nx, ny);
    nNodes = size(nodes, 1);
    supportWidth = cfg.supportScale * [p.L/(nx-1), p.W/(ny-1)];

    [K, M, F] = assembleEFGMDomain2D(nodes, nx, ny, p, cfg, supportWidth);
    [~, rightEdges, topEdges, leftNodes] = buildBoundaryEdges(nx, ny);

    % Convection on right and top boundaries
    [Kr, Fr] = assembleEFGMConvection2D(nodes, rightEdges, p.h, p.Tinf, ...
        nNodes, supportWidth, cfg.nGaussBoundary);
    [Kt, Ft] = assembleEFGMConvection2D(nodes, topEdges, p.h, p.Tinf, ...
        nNodes, supportWidth, cfg.nGaussBoundary);

    K = K + Kr + Kt;
    F = F + Fr + Ft;
    C = assembleDirichletRows2D(nodes, leftNodes, supportWidth);
    g = p.T1 * ones(numel(leftNodes), 1);

    switch upper(method)
        case 'LMM'
            Z = sparse(size(C,1), size(C,1));

            % Steady state
            steadySol = [K, C'; C, Z] \ [F; g];
            steadyCoef = steadySol(1:nNodes);

            % Transient
            A = M + p.alpha * p.dt * K;
            B = M - (1 - p.alpha) * p.dt * K;
            Aug = [A, C'; C, Z];

            nSteps = round(p.tEnd / p.dt);
            times = (0:nSteps)' * p.dt;
            history = zeros(nNodes, nSteps+1);

            T = p.Ti * ones(nNodes, 1);
            history(:,1) = evalEFGMField2D(nodes, nodes, T, supportWidth);

            for it = 1:nSteps
                rhs = B * T + p.dt * F;
                sol = Aug \ [rhs; g];
                T = sol(1:nNodes);
                history(:,it+1) = evalEFGMField2D(nodes, nodes, T, supportWidth);
            end

        case 'PM'
            alphaPenalty = cfg.penaltyScale * max(full(diag(K)));
            Kp = alphaPenalty * (C' * C);
            Fp = alphaPenalty * (C' * g);

            Kb = K + Kp;
            Fb = F + Fp;

            % Steady state
            steadyCoef = Kb \ Fb;

            % Transient
            A = M + p.alpha * p.dt * Kb;
            B = M - (1 - p.alpha) * p.dt * Kb;

            nSteps = round(p.tEnd / p.dt);
            times = (0:nSteps)' * p.dt;
            history = zeros(nNodes, nSteps+1);

            T = p.Ti * ones(nNodes, 1);
            history(:,1) = evalEFGMField2D(nodes, nodes, T, supportWidth);

            for it = 1:nSteps
                rhs = B * T + p.dt * Fb;
                T = A \ rhs;
                history(:,it+1) = evalEFGMField2D(nodes, nodes, T, supportWidth);
            end

        otherwise
            error('Unknown method. Use ''LMM'' or ''PM''.');
    end

    result.nodes   = nodes;
    result.elems   = elems;
    result.times   = times;
    result.history = history;
    result.steady  = evalEFGMField2D(nodes, nodes, steadyCoef, supportWidth);
    result.method  = method;
    result.nx      = nx;
    result.ny      = ny;
    result.params  = p;
end

function [K, M, F] = assembleEFGMDomain2D(nodes, nx, ny, p, cfg, supportWidth)
    nNodes = size(nodes, 1);
    K = sparse(nNodes, nNodes);
    M = sparse(nNodes, nNodes);
    F = zeros(nNodes, 1);
    x = linspace(0, p.L, nx);
    y = linspace(0, p.W, ny);
    [gp, gw] = gaussRule(cfg.nGaussDomain);

    for i = 1:(nx-1)
        for j = 1:(ny-1)
            dx = x(i+1) - x(i);
            dy = y(j+1) - y(j);
            xCenter = 0.5 * (x(i) + x(i+1));
            yCenter = 0.5 * (y(j) + y(j+1));
            jacobian = 0.25 * dx * dy;
            for a = 1:numel(gp)
                for b = 1:numel(gp)
                    xg = xCenter + 0.5*dx*gp(a);
                    yg = yCenter + 0.5*dy*gp(b);
                    weight = gw(a) * gw(b) * jacobian;
                    [ids, phi, dphidx, dphidy] = efgm_shape_2d(xg, yg, nodes, supportWidth);
                    ph = phi(:);
                    bx = dphidx(:);
                    by = dphidy(:);
                    K(ids,ids) = K(ids,ids) + p.k * (bx*bx' + by*by') * weight;
                    M(ids,ids) = M(ids,ids) + p.rho*p.cp * (ph*ph') * weight;
                    F(ids) = F(ids) + p.Q * ph * weight;
                end
            end
        end
    end
end

function [Kb, Fb] = assembleEFGMConvection2D(nodes, edges, h, Tinf, nNodes, supportWidth, nGauss)
    Kb = sparse(nNodes, nNodes);
    Fb = zeros(nNodes, 1);
    [gp, gw] = gaussRule(nGauss);

    for e = 1:size(edges,1)
        p0 = nodes(edges(e,1),:);
        p1 = nodes(edges(e,2),:);
        edgeLength = norm(p1 - p0);
        for g = 1:numel(gp)
            s = 0.5 * (gp(g) + 1);
            xy = p0 + s * (p1 - p0);
            weight = 0.5 * edgeLength * gw(g);
            [ids, phi] = efgm_shape_2d(xy(1), xy(2), nodes, supportWidth);
            ph = phi(:);
            Kb(ids,ids) = Kb(ids,ids) + h * (ph*ph') * weight;
            Fb(ids) = Fb(ids) + h * Tinf * ph * weight;
        end
    end
end

function C = assembleDirichletRows2D(nodes, boundaryNodes, supportWidth)
    C = sparse(numel(boundaryNodes), size(nodes,1));
    for i = 1:numel(boundaryNodes)
        node = boundaryNodes(i);
        [ids, phi] = efgm_shape_2d(nodes(node,1), nodes(node,2), nodes, supportWidth);
        C(i,ids) = phi(:).';
    end
end

function Tq = evalEFGMField2D(queryPoints, nodes, coeff, supportWidth)
    Tq = zeros(size(queryPoints,1),1);
    for i = 1:size(queryPoints,1)
        [ids, phi] = efgm_shape_2d(queryPoints(i,1), queryPoints(i,2), nodes, supportWidth);
        Tq(i) = phi(:).' * coeff(ids);
    end
end

function [gp, gw] = gaussRule(nGauss)
    switch nGauss
        case 2
            gp = [-0.577350269189626; 0.577350269189626];
            gw = [1.0; 1.0];
        case 3
            gp = [-0.774596669241483; 0.0; 0.774596669241483];
            gw = [0.555555555555556; 0.888888888888889; 0.555555555555556];
        case 4
            gp = [-0.861136311594053; -0.339981043584856; ...
                   0.339981043584856;  0.861136311594053];
            gw = [ 0.347854845137454;  0.652145154862546; ...
                   0.652145154862546;  0.347854845137454];
        otherwise
            error('Unsupported Gauss rule: %d', nGauss);
    end
end

function [nodes, elems] = createStructuredMesh(L, W, nx, ny)
    x = linspace(0, L, nx);
    y = linspace(0, W, ny);

    % Node numbering:
    % x changes by columns, y changes within each column
    [X, Y] = meshgrid(x, y);
    nodes = [X(:), Y(:)];

    elems = zeros((nx-1)*(ny-1), 4);
    e = 0;
    for i = 1:nx-1
        for j = 1:ny-1
            n1 = j     + (i-1)*ny;
            n2 = j     +  i   *ny;
            n3 = j + 1 +  i   *ny;
            n4 = j + 1 + (i-1)*ny;
            e = e + 1;
            elems(e,:) = [n1, n2, n3, n4];
        end
    end
end

function [leftEdges, rightEdges, topEdges, leftNodes] = buildBoundaryEdges(nx, ny)
    leftNodes  = (1:ny)';
    rightNodes = ((nx-1)*ny + (1:ny))';
    topNodes   = (((0:nx-1)*ny) + ny)';

    leftEdges  = [leftNodes(1:end-1),  leftNodes(2:end)];
    rightEdges = [rightNodes(1:end-1), rightNodes(2:end)];
    topEdges   = [topNodes(1:end-1),   topNodes(2:end)];
end

function plotVerticalProfile(result, xline, timesToPlot, figTitle, figureDir)
    tol = 1e-10;
    ids = find(abs(result.nodes(:,1) - xline) < tol);

    if isempty(ids)
        error('No nodes found on x = %.5f. Choose a nodal line.', xline);
    end

    [~, order] = sort(result.nodes(ids,2));
    ids = ids(order);

    fig = figure('Name', figTitle, 'Color', 'w');
    hold on;
    for i = 1:numel(timesToPlot)
        [~, k] = min(abs(result.times - timesToPlot(i)));
        plot(result.nodes(ids,2) / result.params.W, result.history(ids,k), '-o', ...
            'DisplayName', sprintf('t = %g s', result.times(k)));
    end
    grid on;
    xlabel('y/W');
    ylabel('Temperature, T (^oC)');
    title(figTitle);
    legend('Location', 'best');
    save_png(fig,figureDir,['heat_transfer_2d_linear_',sanitize_filename(figTitle),'.png']);
end

function save_png(fig,figureDir,fileName)
drawnow;
target = fullfile(figureDir,fileName);
if exist('exportgraphics','file') == 2
    exportgraphics(fig,target,'Resolution',300);
else
    print(fig,target,'-dpng','-r300');
end
end

function safeName = sanitize_filename(rawName)
safeName = lower(regexprep(rawName,'[^a-zA-Z0-9]+','_'));
safeName = regexprep(safeName,'(^_+|_+$)','');
end

function printSampleTable(result, pts)
    tol = 1e-10;
    fprintf('   x        y        T (degC)\n');
    fprintf('-------------------------------\n');
    for i = 1:size(pts,1)
        x = pts(i,1);
        y = pts(i,2);
        idx = find(abs(result.nodes(:,1)-x) < tol & abs(result.nodes(:,2)-y) < tol, 1);

        if isempty(idx)
            fprintf('%6.2f   %6.2f   %s\n', x, y, 'not on mesh');
        else
            fprintf('%6.2f   %6.2f   %10.4f\n', x, y, result.steady(idx));
        end
    end
    fprintf('\n');
end

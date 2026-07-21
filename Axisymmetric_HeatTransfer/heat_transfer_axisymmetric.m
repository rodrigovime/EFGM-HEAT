function heat_transfer_axisymmetric
%HEAT_TRANSFER_AXISYMMETRIC Solve radial and axisymmetric EFGM benchmarks.
% Chapter 8 reconstruction using MLS-based element-free Galerkin assembly.

close all;
clc;
format compact;

scriptDir = fileparts(mfilename('fullpath'));
figureDir = fullfile(scriptDir,'figures');
addpath(fullfile(fileparts(scriptDir),'Common_HeatTransfer'));
if ~exist(figureDir,'dir')
    mkdir(figureDir);
end

%% User-adjustable controls
makePlots = true;
case1Nodes = [11, 21];
case1Dt = 100;                         % s
case1Times = [500 1000 2000 3000 5000];
case1Theta = 0.5;                      % 0.5 = Crank-Nicolson

case2SteadyGrid = [9, 9];
case2TransientGrid = [17, 17];
case2Dt = 100;
case2Times = [1000 1500 2000 3000 5000 10000];
picardAbsTol = 1.0e-8;
picardRelTol = 1.0e-10;
picardMaxIter = 50;
picardRelaxation = 1.0;

cfg.supportScale = 4.0;
cfg.nGaussDomain = 3;
cfg.nGaussBoundary = 4;

%% Corrected physical data: Case I
p1.R = 1.0;                       % m
p1.k = 400.0;                     % W/(m K)
p1.cp = 400.0;                    % J/(kg K)
p1.rho = 10000.0;                 % kg/m^3
p1.qdot = 100000.0;               % W/m^3
p1.Tboundary = 100.0;             % degC
p1.Tinitial = 100.0;              % degC
p1.alpha = p1.k/(p1.rho*p1.cp);   % m^2/s

fprintf('\n%s\n', repmat('=',1,76));
fprintf('CHAPTER 8 - AXISYMMETRIC HEAT TRANSFER ANALYSIS - EFGM\n');
fprintf('%s\n', repmat('=',1,76));
fprintf('Case I corrections used: cp = %.0f J/(kg K), T_ini = T_o = %.0f degC.\n', ...
    p1.cp, p1.Tboundary);
fprintf('Case I thermal diffusivity: alpha = %.6g m^2/s.\n',p1.alpha);

%% Solve Case I on 11- and 21-node radial EFGM grids
case1Results = cell(numel(case1Nodes),1);
for ig = 1:numel(case1Nodes)
    case1Results{ig} = solveCase1EFGM(case1Nodes(ig),p1,case1Dt, ...
        case1Times,case1Theta,cfg);
end

rCheck1 = (0:0.2:0.8).';
TsteadyExact1 = p1.Tboundary + ...
    p1.qdot*(p1.R^2-rCheck1.^2)/(4*p1.k);
Tsteady11 = interp1(case1Results{1}.r,case1Results{1}.Tsteady,rCheck1,'linear');
Tsteady21 = interp1(case1Results{2}.r,case1Results{2}.Tsteady,rCheck1,'linear');

publishedLMM21 = [162.887;160.125;152.571;140.040;122.517];
publishedPM21  = [162.885;160.113;152.552;140.023;122.517];
publishedFEM21 = [162.629;160.042;152.524;140.013;122.513];

case1SteadyTable = table(rCheck1,TsteadyExact1,Tsteady11,Tsteady21, ...
    publishedLMM21,publishedPM21,publishedFEM21, ...
    'VariableNames',{'r_m','Exact_degC','EFGM_11_degC','EFGM_21_degC', ...
    'Published_LMM_21','Published_PM_21','Published_FEM_21'});
fprintf('\nCASE I - STEADY TEMPERATURE BENCHMARK\n');
disp(case1SteadyTable);

nBesselTerms = 80;
TcenterExact = zeros(numel(case1Times),1);
for it = 1:numel(case1Times)
    TcenterExact(it) = case1ExactTransient(0,case1Times(it),p1,nBesselTerms);
end
TcenterEFGM21 = case1Results{2}.Tsave(1,:).';
case1TransientTable = table(case1Times(:),TcenterExact,TcenterEFGM21, ...
    abs(TcenterEFGM21-TcenterExact), ...
    'VariableNames',{'time_s','Exact_center_degC','EFGM_21_center_degC', ...
    'Absolute_error_degC'});
fprintf('\nCASE I - TRANSIENT CENTERLINE CHECK\n');
disp(case1TransientTable);

%% Corrected physical data: Case II
p2.R = 0.5;                       % m
p2.L = 1.0;                       % m
p2.k0 = 386.0;                    % W/(m K)
p2.betaK = 1.0e-4;                % 1/K
p2.cp0 = 383.1;                   % J/(kg K)
p2.betaCp = 1.0e-4;               % 1/K
p2.rho0 = 8954.0;                 % kg/m^3
p2.betaRho = 1.0e-5;              % 1/K
p2.Tbottom = 200.0;               % degC, z = 0
p2.Tinf = 20.0;                   % degC
p2.h = 100.0;                     % W/(m^2 K)
p2.Tinitial = 0.0;                % degC
p2.qdot = 0.0;                    % W/m^3

fprintf('\nCase II assumption: qdot = %.1f W/m^3 (not supplied in Table 8.4).\n', ...
    p2.qdot);
fprintf('Case II bottom T = %.0f degC at z/L = 0; top and side convection to %.0f degC.\n', ...
    p2.Tbottom,p2.Tinf);

%% Case II steady nonlinear EFGM solution
NrS = case2SteadyGrid(1);
NzS = case2SteadyGrid(2);
[rS,zS,Tsteady2,steadyInfo] = solveCase2SteadyEFGM(NrS,NzS,p2,cfg, ...
    picardAbsTol,picardRelTol,picardMaxIter,picardRelaxation);

fprintf('\nCASE II - STEADY NONLINEAR EFGM SOLUTION\n');
fprintf('Grid: %d x %d = %d nodes; Picard iterations: %d; final change: %.3e degC.\n', ...
    NrS,NzS,NrS*NzS,steadyInfo.iterations,steadyInfo.finalChange);

rQuery = [0;0;0;0; 0.25;0.25;0.25;0.25; 0.50;0.50;0.50;0.50];
zQuery = [1;0.75;0.50;0.25; 1;0.75;0.50;0.25; 1;0.75;0.50;0.25];
publishedLMM2 = [121.758;131.365;147.729;171.169; ...
                 120.247;129.597;145.794;169.479; ...
                 115.624;124.533;140.091;162.989];
publishedPM2 =  [121.758;131.364;147.728;171.168; ...
                 120.247;129.596;145.793;169.495; ...
                 115.624;124.532;140.090;162.988];
publishedFEM2 = [121.640;131.348;147.861;171.422; ...
                 119.940;129.470;145.732;169.653; ...
                 115.436;124.399;140.016;162.753];

Tsteady2Matrix = vectorToRZMatrix(Tsteady2,NrS,NzS);
Tefgm2 = interp2(rS.',zS,Tsteady2Matrix,rQuery,zQuery,'linear');
TefgmVsFemPercent = 100*abs(Tefgm2-publishedFEM2)./abs(publishedFEM2);
case2SteadyTable = table(rQuery,zQuery,Tefgm2,publishedLMM2,publishedPM2, ...
    publishedFEM2,TefgmVsFemPercent, ...
    'VariableNames',{'r_m','z_m','EFGM_degC','Published_LMM_degC', ...
    'Published_PM_degC','Published_FEM_degC','EFGM_vs_FEM_percent'});
disp(case2SteadyTable);

%% Case II transient nonlinear EFGM solution
NrT = case2TransientGrid(1);
NzT = case2TransientGrid(2);
[rT,zT,Tsave2,transientInfo] = solveCase2TransientEFGM(NrT,NzT,p2,cfg, ...
    case2Dt,case2Times,picardAbsTol,picardRelTol,picardMaxIter, ...
    picardRelaxation);

fprintf('\nCASE II - TRANSIENT NONLINEAR EFGM SOLUTION\n');
fprintf('Grid: %d x %d = %d nodes; dt = %.0f s; final time = %.0f s.\n', ...
    NrT,NzT,NrT*NzT,case2Dt,case2Times(end));
fprintf('Maximum Picard iterations in one step: %d; mean: %.2f.\n', ...
    max(transientInfo.iterationsPerStep),mean(transientInfo.iterationsPerStep));
fprintf('Largest final Picard change over all steps: %.3e degC.\n', ...
    max(transientInfo.finalChangePerStep));

[~,iHalfRadius] = min(abs(rT-0.5*p2.R));
TtopAxis = zeros(numel(case2Times),1);
TtopHalfRadius = zeros(numel(case2Times),1);
for it = 1:numel(case2Times)
    Tmat = vectorToRZMatrix(Tsave2(:,it),NrT,NzT);
    TtopAxis(it) = Tmat(end,1);
    TtopHalfRadius(it) = Tmat(end,iHalfRadius);
end
case2TransientTable = table(case2Times(:),TtopAxis,TtopHalfRadius, ...
    'VariableNames',{'time_s','T_at_rOverR_0_zOverL_1_degC', ...
    'T_at_rOverR_0p5_zOverL_1_degC'});
disp(case2TransientTable);

%% Plots
if makePlots
    fig = figure('Color','w','Name','Chapter 8 - Case I steady EFGM');
    rFine = linspace(0,p1.R,401).';
    Tfine = p1.Tboundary + p1.qdot*(p1.R^2-rFine.^2)/(4*p1.k);
    plot(rFine/p1.R,Tfine,'k-','LineWidth',1.6);
    hold on;
    plot(case1Results{1}.r/p1.R,case1Results{1}.Tsteady,'bo','MarkerSize',5,'LineWidth',1.0);
    plot(case1Results{2}.r/p1.R,case1Results{2}.Tsteady,'rs','MarkerSize',4,'LineWidth',1.0);
    grid on; xlabel('r/r_o'); ylabel('Temperature, T (degC)');
    title('Case I: steady radial EFGM temperature');
    legend('Exact','EFGM, 11 nodes','EFGM, 21 nodes','Location','best');
    save_png(fig,figureDir,'heat_transfer_axisymmetric_case1_steady.png');

    fig = figure('Color','w','Name','Chapter 8 - Case I transient EFGM');
    colors1 = lines(numel(case1Times)); hold on;
    curveHandles1 = gobjects(numel(case1Times),1);
    legendText1 = cell(numel(case1Times),1);
    for it = 1:numel(case1Times)
        curveHandles1(it) = plot(case1Results{2}.r/p1.R,case1Results{2}.Tsave(:,it),'-o', ...
            'Color',colors1(it,:),'LineWidth',1.2,'MarkerSize',4);
        legendText1{it} = sprintf('t = %.0f s',case1Times(it));
    end
    grid on; xlabel('r/r_o'); ylabel('Temperature, T (degC)');
    title('Case I: Crank-Nicolson EFGM profiles, 21 nodes');
    legend(curveHandles1,legendText1,'Location','best');
    save_png(fig,figureDir,'heat_transfer_axisymmetric_case1_transient.png');

    fig = figure('Color','w','Name','Chapter 8 - Case II steady EFGM');
    contourf(rS/p2.R,zS/p2.L,Tsteady2Matrix,18,'LineColor','none');
    colorbar; xlabel('r/r_o'); ylabel('z/L');
    title('Case II: steady nonlinear EFGM temperature (degC)');
    axis tight;
    save_png(fig,figureDir,'heat_transfer_axisymmetric_case2_steady.png');

    fig = figure('Color','w','Name','Chapter 8 - Case II transient EFGM');
    colors2 = lines(numel(case2Times));
    legendText2 = cell(numel(case2Times),1);
    curveHandles2 = gobjects(numel(case2Times),1);
    subplot(1,2,1); hold on;
    for it = 1:numel(case2Times)
        Tmat = vectorToRZMatrix(Tsave2(:,it),NrT,NzT);
        curveHandles2(it) = plot(zT/p2.L,Tmat(:,1),'-o', ...
            'Color',colors2(it,:),'LineWidth',1.1,'MarkerSize',3);
        legendText2{it} = sprintf('t = %.0f s',case2Times(it));
    end
    grid on; xlabel('z/L (physical coordinate)'); ylabel('Temperature, T (degC)');
    title('Case II: r/r_o = 0');
    legend(curveHandles2,legendText2,'Location','best');

    subplot(1,2,2); hold on;
    for it = 1:numel(case2Times)
        Tmat = vectorToRZMatrix(Tsave2(:,it),NrT,NzT);
        plot(zT/p2.L,Tmat(:,iHalfRadius),'-o','Color',colors2(it,:), ...
            'LineWidth',1.1,'MarkerSize',3);
    end
    grid on; xlabel('z/L (physical coordinate)'); ylabel('Temperature, T (degC)');
    title(sprintf('Case II: r/r_o = %.3g',rT(iHalfRadius)/p2.R));
    legend(legendText2,'Location','best');
    save_png(fig,figureDir,'heat_transfer_axisymmetric_case2_transient.png');
end

fprintf('\nChapter 8 EFGM calculations completed successfully.\n');

end

%% Local functions
function save_png(fig,figureDir,fileName)
    drawnow;
    target = fullfile(figureDir,fileName);
    if exist('exportgraphics','file') == 2
        exportgraphics(fig,target,'Resolution',300);
    else
        print(fig,target,'-dpng','-r300');
    end
end

function result = solveCase1EFGM(N,p,dt,saveTimes,theta,cfg)
    r = linspace(0,p.R,N).';
    supportWidth = cfg.supportScale * (p.R/(N-1));
    [K,M,f] = assembleCase1EFGM(r,p,cfg,supportWidth);
    [idsR,phiR] = efgm_shape_1d(p.R,r,supportWidth);
    C = sparse(1,N); C(1,idsR)=phiR(:).';
    g = p.Tboundary;

    TsteadyCoef = solve_lmm(K,f,C,g);
    Tsteady = eval_efgm_1d(r,r,TsteadyCoef,supportWidth);

    A = M/dt + theta*K;
    B = M/dt - (1-theta)*K;
    Z = sparse(1,1);
    Aug = [A,C';C,Z];
    Tcoef = p.Tinitial*ones(N,1);
    saveSteps = round(saveTimes/dt);
    nSteps = max(saveSteps);
    Tsave = nan(N,numel(saveTimes));
    for n = 1:nSteps
        rhs = B*Tcoef + f;
        sol = Aug \ [rhs; g];
        Tcoef = sol(1:N);
        iSave = find(saveSteps == n,1,'first');
        if ~isempty(iSave)
            Tsave(:,iSave) = eval_efgm_1d(r,r,Tcoef,supportWidth);
        end
    end
    result.r = r;
    result.Tsteady = Tsteady;
    result.Tsave = Tsave;
end

function [K,M,f] = assembleCase1EFGM(r,p,cfg,supportWidth)
    N=numel(r); K=sparse(N,N); M=sparse(N,N); f=zeros(N,1);
    [gp,gw]=gauss_rule(cfg.nGaussDomain);
    for e=1:(N-1)
        dr=r(e+1)-r(e);
        rc=0.5*(r(e)+r(e+1));
        jacobian=0.5*dr;
        for g=1:numel(gp)
            rg=rc+0.5*dr*gp(g);
            weight=gw(g)*jacobian*2*pi*rg;
            [ids,phi,dphidr]=efgm_shape_1d(rg,r,supportWidth);
            ph=phi(:); br=dphidr(:);
            K(ids,ids)=K(ids,ids)+p.k*(br*br')*weight;
            M(ids,ids)=M(ids,ids)+p.rho*p.cp*(ph*ph')*weight;
            f(ids)=f(ids)+p.qdot*ph*weight;
        end
    end
end

function T = case1ExactTransient(r,t,p,nTerms)
    persistent cachedRoots cachedCount
    if isempty(cachedRoots) || isempty(cachedCount) || cachedCount < nTerms
        rootsJ0 = zeros(nTerms,1);
        for n = 1:nTerms
            bracket = [(n-0.5)*pi, n*pi];
            rootsJ0(n) = fzero(@(x)besselj(0,x),bracket);
        end
        cachedRoots = rootsJ0;
        cachedCount = nTerms;
    else
        rootsJ0 = cachedRoots(1:nTerms);
    end
    x = r(:)/p.R;
    amplitude = p.qdot*p.R^2/(4*p.k);
    fourierNumber = p.alpha*t/p.R^2;
    arguments = bsxfun(@times,x,rootsJ0.');
    basis = besselj(0,arguments);
    coefficients = exp(-rootsJ0.^2*fourierNumber) ./ ...
        (rootsJ0.^3.*besselj(1,rootsJ0));
    transientCorrection = basis*coefficients;
    T = p.Tboundary + amplitude*(1-x.^2) - 8*amplitude*transientCorrection;
    if isscalar(r)
        T = T(1);
    end
end

function [r,z,T,info] = solveCase2SteadyEFGM(Nr,Nz,p,cfg,absTol,relTol,maxIter,omega)
    validateCase2Controls(Nr,Nz,absTol,relTol,maxIter,omega);
    [r,z,nodes,bottomNodes,supportWidth] = rz_geometry(Nr,Nz,p,cfg);
    C = assemble_dirichlet_rows_2d(nodes,bottomNodes,supportWidth);
    g = p.Tbottom * ones(numel(bottomNodes),1);
    T = p.Tinitial*ones(Nr*Nz,1);
    T(bottomNodes)=p.Tbottom;
    converged=false; finalChange=inf;
    for iter=1:maxIter
        [A,b]=assembleCase2EFGM(Nr,Nz,p,cfg,nodes,supportWidth,T,[],inf);
        candidate=solve_lmm(A,b,C,g);
        finalChange=max(abs(candidate-T));
        T=omega*candidate+(1-omega)*T;
        scale=max(1,max(abs(T)));
        if finalChange <= absTol + relTol*scale
            converged=true;
            break;
        end
    end
    if ~converged
        error('Case II steady EFGM Picard iteration failed after %d iterations.',maxIter);
    end
    T = eval_efgm_2d(nodes,nodes,T,supportWidth);
    info.iterations=iter;
    info.finalChange=finalChange;
end

function [r,z,Tsave,info] = solveCase2TransientEFGM(Nr,Nz,p,cfg,dt,saveTimes, ...
    absTol,relTol,maxIter,omega)
    validateCase2Controls(Nr,Nz,absTol,relTol,maxIter,omega);
    if any(abs(saveTimes/dt-round(saveTimes/dt)) > 1.0e-12)
        error('Every Case II save time must be an integer multiple of dt.');
    end
    [r,z,nodes,bottomNodes,supportWidth] = rz_geometry(Nr,Nz,p,cfg);
    C = assemble_dirichlet_rows_2d(nodes,bottomNodes,supportWidth);
    g = p.Tbottom * ones(numel(bottomNodes),1);
    Tprevious = p.Tinitial*ones(Nr*Nz,1);
    Tprevious(bottomNodes)=p.Tbottom;
    saveSteps=round(saveTimes/dt);
    nSteps=max(saveSteps);
    Tsave=nan(Nr*Nz,numel(saveTimes));
    iterationsPerStep=zeros(nSteps,1);
    finalChangePerStep=zeros(nSteps,1);
    for n=1:nSteps
        Titer=Tprevious; converged=false; finalChange=inf;
        for iter=1:maxIter
            [A,b]=assembleCase2EFGM(Nr,Nz,p,cfg,nodes,supportWidth,Titer,Tprevious,dt);
            candidate=solve_lmm(A,b,C,g);
            finalChange=max(abs(candidate-Titer));
            Titer=omega*candidate+(1-omega)*Titer;
            scale=max(1,max(abs(Titer)));
            if finalChange <= absTol + relTol*scale
                converged=true;
                break;
            end
        end
        if ~converged
            error('Case II transient EFGM Picard iteration failed at t = %.6g s.',n*dt);
        end
        Tprevious=Titer;
        iterationsPerStep(n)=iter;
        finalChangePerStep(n)=finalChange;
        iSave=find(saveSteps==n,1,'first');
        if ~isempty(iSave)
            Tsave(:,iSave)=eval_efgm_2d(nodes,nodes,Tprevious,supportWidth);
        end
    end
    info.iterationsPerStep=iterationsPerStep;
    info.finalChangePerStep=finalChangePerStep;
end

function [r,z,nodes,bottomNodes,supportWidth] = rz_geometry(Nr,Nz,p,cfg)
    r=linspace(0,p.R,Nr).';
    z=linspace(0,p.L,Nz).';
    nodes=zeros(Nr*Nz,2);
    bottomNodes=(1:Nr).';
    for j=1:Nz
        for i=1:Nr
            node=(j-1)*Nr+i;
            nodes(node,:)=[r(i),z(j)];
        end
    end
    supportWidth=cfg.supportScale*[p.R/(Nr-1),p.L/(Nz-1)];
end

function [A,b] = assembleCase2EFGM(Nr,Nz,p,cfg,nodes,supportWidth,Tcoef,Tprevious,dt)
    nUnknowns=Nr*Nz;
    A=sparse(nUnknowns,nUnknowns);
    b=zeros(nUnknowns,1);
    r=linspace(0,p.R,Nr);
    z=linspace(0,p.L,Nz);
    [gp,gw]=gauss_rule(cfg.nGaussDomain);
    for i=1:(Nr-1)
        for j=1:(Nz-1)
            dr=r(i+1)-r(i); dz=z(j+1)-z(j);
            rc=0.5*(r(i)+r(i+1)); zc=0.5*(z(j)+z(j+1));
            jacobian=0.25*dr*dz;
            for a=1:numel(gp)
                for c=1:numel(gp)
                    rg=rc+0.5*dr*gp(a);
                    zg=zc+0.5*dz*gp(c);
                    weight=gw(a)*gw(c)*jacobian*2*pi*rg;
                    [ids,phi,dphidr,dphidz]=efgm_shape_2d(rg,zg,nodes,supportWidth);
                    ph=phi(:); Tgp=ph.'*Tcoef(ids);
                    kNode=p.k0*(1+p.betaK*Tgp);
                    cpNode=p.cp0*(1+p.betaCp*Tgp);
                    rhoNode=p.rho0*(1-p.betaRho*Tgp);
                    if kNode<=0 || cpNode<=0 || rhoNode<=0
                        error('A Case II EFGM temperature-dependent property became non-positive.');
                    end
                    br=dphidr(:); bz=dphidz(:);
                    A(ids,ids)=A(ids,ids)+kNode*(br*br'+bz*bz')*weight;
                    b(ids)=b(ids)+p.qdot*ph*weight;
                    if isfinite(dt)
                        mass=rhoNode*cpNode*(ph*ph')*weight;
                        A(ids,ids)=A(ids,ids)+mass/dt;
                        b(ids)=b(ids)+(mass/dt)*Tprevious(ids);
                    end
                end
            end
        end
    end
    [Kside,Fside]=assemble_case2_convection(nodes,Nr,Nz,p,supportWidth,cfg.nGaussBoundary,'side');
    [Ktop,Ftop]=assemble_case2_convection(nodes,Nr,Nz,p,supportWidth,cfg.nGaussBoundary,'top');
    A=A+Kside+Ktop;
    b=b+Fside+Ftop;
end

function [Kc,Fc] = assemble_case2_convection(nodes,Nr,Nz,p,supportWidth,nGauss,where)
    Kc=sparse(Nr*Nz,Nr*Nz); Fc=zeros(Nr*Nz,1);
    r=linspace(0,p.R,Nr); z=linspace(0,p.L,Nz);
    [gp,gw]=gauss_rule(nGauss);
    switch lower(where)
        case 'side'
            for j=1:(Nz-1)
                dz=z(j+1)-z(j); zc=0.5*(z(j)+z(j+1));
                for g=1:numel(gp)
                    point=[p.R,zc+0.5*dz*gp(g)];
                    weight=gw(g)*0.5*dz*2*pi*p.R;
                    [ids,phi]=efgm_shape_2d(point(1),point(2),nodes,supportWidth);
                    ph=phi(:);
                    Kc(ids,ids)=Kc(ids,ids)+p.h*(ph*ph')*weight;
                    Fc(ids)=Fc(ids)+p.h*p.Tinf*ph*weight;
                end
            end
        case 'top'
            for i=1:(Nr-1)
                dr=r(i+1)-r(i); rc=0.5*(r(i)+r(i+1));
                for g=1:numel(gp)
                    rg=rc+0.5*dr*gp(g);
                    point=[rg,p.L];
                    weight=gw(g)*0.5*dr*2*pi*rg;
                    [ids,phi]=efgm_shape_2d(point(1),point(2),nodes,supportWidth);
                    ph=phi(:);
                    Kc(ids,ids)=Kc(ids,ids)+p.h*(ph*ph')*weight;
                    Fc(ids)=Fc(ids)+p.h*p.Tinf*ph*weight;
                end
            end
        otherwise
            error('Unknown Case II convection boundary: %s',where);
    end
end

function C = assemble_dirichlet_rows_2d(nodes,boundaryNodes,supportWidth)
    C=sparse(numel(boundaryNodes),size(nodes,1));
    for i=1:numel(boundaryNodes)
        node=boundaryNodes(i);
        [ids,phi]=efgm_shape_2d(nodes(node,1),nodes(node,2),nodes,supportWidth);
        C(i,ids)=phi(:).';
    end
end

function Tcoef = solve_lmm(A,b,C,g)
    Z=sparse(size(C,1),size(C,1));
    sol=[A,C';C,Z]\[b;g(:)];
    Tcoef=sol(1:size(A,1));
end

function values = eval_efgm_1d(query,nodes,Tcoef,supportWidth)
    values=zeros(numel(query),1);
    for q=1:numel(query)
        [ids,phi]=efgm_shape_1d(query(q),nodes,supportWidth);
        values(q)=phi(:).'*Tcoef(ids);
    end
end

function values = eval_efgm_2d(query,nodes,Tcoef,supportWidth)
    values=zeros(size(query,1),1);
    for q=1:size(query,1)
        [ids,phi]=efgm_shape_2d(query(q,1),query(q,2),nodes,supportWidth);
        values(q)=phi(:).'*Tcoef(ids);
    end
end

function [gp,gw]=gauss_rule(nGauss)
    switch nGauss
        case 2
            gp=[-0.577350269189626;0.577350269189626];
            gw=[1.0;1.0];
        case 3
            gp=[-0.774596669241483;0.0;0.774596669241483];
            gw=[0.555555555555556;0.888888888888889;0.555555555555556];
        case 4
            gp=[-0.861136311594053;-0.339981043584856;0.339981043584856;0.861136311594053];
            gw=[0.347854845137454;0.652145154862546;0.652145154862546;0.347854845137454];
        otherwise
            error('Unsupported Gauss rule: %d',nGauss);
    end
end

function Tmatrix = vectorToRZMatrix(Tvector,Nr,Nz)
    Tmatrix = reshape(Tvector,Nr,Nz).';
end

function validateCase2Controls(Nr,Nz,absTol,relTol,maxIter,omega)
    if Nr < 3 || Nz < 3 || Nr ~= round(Nr) || Nz ~= round(Nz)
        error('Case II requires integer Nr,Nz >= 3.');
    end
    if absTol <= 0 || relTol < 0 || maxIter < 1 || maxIter ~= round(maxIter)
        error('Invalid Case II Picard convergence controls.');
    end
    if omega <= 0 || omega > 1
        error('Picard relaxation must satisfy 0 < omega <= 1.');
    end
end

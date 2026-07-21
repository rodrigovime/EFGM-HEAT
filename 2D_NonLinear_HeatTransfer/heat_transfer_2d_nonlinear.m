function heat_transfer_2d_nonlinear
%HEAT_TRANSFER_2D_NONLINEAR Solve a 2-D nonlinear heat-transfer benchmark.
% Chapter 5 reconstruction using MLS-based element-free Galerkin assembly.
%
% IMPORTANT SOURCE LIMITATION
% The supplied scan omits printed pages 44--55, including Figure 5.1,
% Table 5.1, all numerical input, and all Chapter 5 results. The values
% below are therefore a clearly labeled demonstration dataset.

clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
figureDir = fullfile(scriptDir,'figures');
addpath(fullfile(fileparts(scriptDir),'Common_HeatTransfer'));
if ~exist(figureDir,'dir')
    mkdir(figureDir);
end

%% Demonstration data
par.L = 1.0; par.W = 1.0;                    % m
par.k0 = 386.0; par.beta1 = 1.0e-4;         % W/(m K), 1/K
par.C0 = 383.1; par.beta2 = 1.0e-4;         % J/(kg K), 1/K
par.rho0 = 8954.0; par.beta3 = 1.0e-5;      % kg/m^3, 1/K
par.Q = 0.0;                                 % W/m^3
par.Tini = 20.0;                             % degC
par.T1 = 200.0;                              % x=0, degC
par.T2 = 20.0;                               % y=0, degC
par.T3 = 20.0;                               % x=L, degC
par.T4 = 20.0;                               % y=W, degC
par.dt = 100.0; par.tEnd = 10000.0;         % s
par.picardTol = 1.0e-8; par.picardMax = 60; par.relax = 1.0;

cfg.supportScale = 4.0;
cfg.nGauss = 3;
conductivityModel = 'corrected';            % 'corrected' or 'printed'
conductivityModel = validatestring(conductivityModel, {'corrected','printed'});
assert(abs(par.tEnd/par.dt-round(par.tEnd/par.dt))<1e-12, ...
    'tEnd must be an integer multiple of dt.');

nx = 21; ny = 21;
[nodes,boundaryNodes,boundaryValues] = rectangle_geometry(nx,ny,par);
supportWidth = cfg.supportScale * [par.L/(nx-1), par.W/(ny-1)];
C = assemble_dirichlet_rows(nodes,boundaryNodes,supportWidth);
N = size(nodes,1);

%% Nonlinear steady EFGM solution
Tcoef0 = mean([par.T1 par.T2 par.T3 par.T4]) * ones(N,1);
[TsteadyCoef,steadyIterations] = solve_steady_efgm(Tcoef0,nodes,nx,ny,par,cfg, ...
    supportWidth,C,boundaryValues,conductivityModel);
Tsteady = eval_efgm_field(nodes,nodes,TsteadyCoef,supportWidth);

fprintf('\nCHAPTER 5: 2-D NONLINEAR RECTANGLE - EFGM\n');
fprintf('Grid: %d x %d = %d nodes\n',nx,ny,N);
fprintf('Dataset status: DEMONSTRATION; Table 5.1 is absent from the scan.\n');
fprintf('Conductivity model: %s\n',conductivityModel);
if strcmpi(conductivityModel,'corrected')
    fprintf('Formula used: k(T) = k0*(1 + beta1*T).\n');
else
    fprintf('Formula used: k(T) = k0*T (literal printed form).\n');
end
fprintf('Boundary method: EFGM with Lagrange multipliers at boundary nodes.\n');
fprintf('Corner convention: x-face prescribed temperatures take precedence.\n');
fprintf('Steady Picard iterations: %d\n',steadyIterations);
fprintf('Steady range: %.6f to %.6f degC\n\n',min(Tsteady),max(Tsteady));

%% Backward-Euler transient EFGM solution with Picard iteration
Tcoef = par.Tini*ones(N,1);
reportTimes = [500 1000 2000 3000 5000 10000];
assert(all(abs(reportTimes/par.dt-round(reportTimes/par.dt))<1e-12) && ...
       all(reportTimes<=par.tEnd),'Every report time must be reached exactly.');
centerHistory = nan(round(par.tEnd/par.dt)+1,2);
Tphys0 = eval_efgm_field(nodes,nodes,Tcoef,supportWidth);
Tphys0(boundaryNodes) = boundaryValues;
centerHistory(1,:) = [0,sample_field(Tphys0,nodes,[0.5 0.5])];
snapshots = nan(N,numel(reportTimes));

for step=1:round(par.tEnd/par.dt)
    Told=Tcoef; Titer=Tcoef; converged=false;
    for iteration=1:par.picardMax
        [K,M,f]=assemble_efgm_rectangle(Titer,nodes,nx,ny,par,cfg, ...
            supportWidth,conductivityModel);
        A=M/par.dt+K; rhs=(M/par.dt)*Told+f;
        Tnew=solve_lmm(A,rhs,C,boundaryValues);
        Tnew=par.relax*Tnew+(1-par.relax)*Titer;
        residual=norm(Tnew-Titer,inf)/max(1,norm(Tnew,inf));
        Titer=Tnew;
        if residual<par.picardTol; converged=true; break; end
    end
    if ~converged
        error('Chapter5:PicardFailure', ...
            'Picard iteration failed at t=%.1f s (relative change %.3e).', ...
            step*par.dt,residual);
    end
    Tcoef=Titer; time=step*par.dt;
    Tphys = eval_efgm_field(nodes,nodes,Tcoef,supportWidth);
    centerHistory(step+1,:)=[time,sample_field(Tphys,nodes,[0.5 0.5])];
    it=find(abs(reportTimes-time)<0.5*par.dt,1);
    if ~isempty(it); snapshots(:,it)=Tphys; end
end

fprintf('Transient center temperature at t = %.0f s: %.6f degC\n', ...
    par.tEnd,centerHistory(end,2));

X=reshape(nodes(:,1),nx,ny); Y=reshape(nodes(:,2),nx,ny);
fig = figure('Name','Chapter 5 nonlinear EFGM solution','Color','w');
subplot(1,2,1);
contourf(X,Y,reshape(Tsteady,nx,ny),18,'LineStyle','none');
axis equal tight; colorbar; xlabel('x/L'); ylabel('y/W');
title('Steady EFGM temperature, degC');

subplot(1,2,2);
plot(centerHistory(:,1),centerHistory(:,2),'LineWidth',1.5);
grid on; xlabel('Time, s'); ylabel('T(0.5,0.5), degC');
title('Center-temperature history');
save_png(fig,figureDir,'heat_transfer_2d_nonlinear_solution.png');

fig = figure('Name','Chapter 5 transient EFGM centerline profiles','Color','w'); hold on;
query=[linspace(0,1,nx)',0.5*ones(nx,1)];
for it=1:numel(reportTimes)
    profile=sample_field(snapshots(:,it),nodes,query);
    plot(query(:,1),profile,'LineWidth',1.2, ...
        'DisplayName',sprintf('t = %g s',reportTimes(it)));
end
xlabel('x/L at y/W=0.5'); ylabel('Temperature, degC'); grid on;
legend('Location','best');
save_png(fig,figureDir,'heat_transfer_2d_nonlinear_centerline_profiles.png');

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

function [nodes,boundaryNodes,boundaryValues] = rectangle_geometry(nx,ny,par)
    x=linspace(0,par.L,nx); y=linspace(0,par.W,ny);
    id=@(i,j) i+(j-1)*nx;
    nodes=zeros(nx*ny,2);
    boundaryNodes=[]; boundaryValues=[];
    for j=1:ny
        for i=1:nx
            node=id(i,j);
            nodes(node,:)=[x(i),y(j)];
            if i==1
                boundaryNodes(end+1,1)=node; boundaryValues(end+1,1)=par.T1; %#ok<AGROW>
            elseif i==nx
                boundaryNodes(end+1,1)=node; boundaryValues(end+1,1)=par.T3; %#ok<AGROW>
            elseif j==1
                boundaryNodes(end+1,1)=node; boundaryValues(end+1,1)=par.T2; %#ok<AGROW>
            elseif j==ny
                boundaryNodes(end+1,1)=node; boundaryValues(end+1,1)=par.T4; %#ok<AGROW>
            end
        end
    end
end

function [Tcoef,iteration] = solve_steady_efgm(Tcoef,nodes,nx,ny,par,cfg, ...
    supportWidth,C,boundaryValues,model)
    converged=false;
    for iteration=1:par.picardMax
        [K,~,f]=assemble_efgm_rectangle(Tcoef,nodes,nx,ny,par,cfg,supportWidth,model);
        Tnew=solve_lmm(K,f,C,boundaryValues);
        Tnew=par.relax*Tnew+(1-par.relax)*Tcoef;
        residual=norm(Tnew-Tcoef,inf)/max(1,norm(Tnew,inf));
        Tcoef=Tnew;
        if residual<par.picardTol; converged=true; break; end
    end
    if ~converged
        error('Chapter5:SteadyPicardFailure', ...
            'Steady Picard iteration failed (relative change %.3e).',residual);
    end
end

function [K,M,f] = assemble_efgm_rectangle(Tcoef,nodes,nx,ny,par,cfg,supportWidth,model)
    nNodes = size(nodes,1);
    K=sparse(nNodes,nNodes);
    M=sparse(nNodes,nNodes);
    f=zeros(nNodes,1);
    x=linspace(0,par.L,nx); y=linspace(0,par.W,ny);
    [gp,gw]=gauss_rule(cfg.nGauss);

    for i=1:(nx-1)
        for j=1:(ny-1)
            dx=x(i+1)-x(i); dy=y(j+1)-y(j);
            xc=0.5*(x(i)+x(i+1)); yc=0.5*(y(j)+y(j+1));
            jacobian=0.25*dx*dy;
            for a=1:numel(gp)
                for b=1:numel(gp)
                    xg=xc+0.5*dx*gp(a);
                    yg=yc+0.5*dy*gp(b);
                    weight=gw(a)*gw(b)*jacobian;
                    [ids,phi,dphidx,dphidy]=efgm_shape_2d(xg,yg,nodes,supportWidth);
                    ph=phi(:);
                    Tgp=ph.'*Tcoef(ids);
                    kappa=k_law(Tgp,par,model);
                    rhoc=rho_law(Tgp,par)*c_law(Tgp,par);
                    bx=dphidx(:); by=dphidy(:);
                    K(ids,ids)=K(ids,ids)+kappa*(bx*bx'+by*by')*weight;
                    M(ids,ids)=M(ids,ids)+rhoc*(ph*ph')*weight;
                    f(ids)=f(ids)+par.Q*ph*weight;
                end
            end
        end
    end
end

function C = assemble_dirichlet_rows(nodes,boundaryNodes,supportWidth)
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

function values=eval_efgm_field(query,nodes,Tcoef,supportWidth)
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
        otherwise
            error('Unsupported Gauss rule: %d',nGauss);
    end
end

function k = k_law(T,par,model)
    switch lower(model)
        case 'corrected'
            k=par.k0*(1+par.beta1*T);
        case 'printed'
            k=par.k0*T;
        otherwise
            error('Chapter5:UnknownModel','Unknown conductivity model: %s',model);
    end
    if any(k<=0)
        error('Chapter5:NonphysicalProperty','Conductivity became nonpositive.');
    end
end

function c = c_law(T,par)
    c=par.C0*(1+par.beta2*T);
    if any(c<=0)
        error('Chapter5:NonphysicalProperty','Specific heat became nonpositive.');
    end
end

function rho = rho_law(T,par)
    rho=par.rho0*(1-par.beta3*T);
    if any(rho<=0)
        error('Chapter5:NonphysicalProperty','Density became nonpositive.');
    end
end

function values=sample_field(T,nodes,query)
    values=zeros(size(query,1),1);
    for q=1:size(query,1)
        [~,a]=min(sum((nodes-query(q,:)).^2,2));
        values(q)=T(a);
    end
end

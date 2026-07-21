function heat_transfer_3d_linear
%HEAT_TRANSFER_3D_LINEAR Solve a 3-D linear heat-transfer benchmark using EFGM.
% Chapter 6 reconstruction with MLS shape functions, background-cell
% Galerkin integration, convection-boundary integration, and Lagrange
% multiplier enforcement of the prescribed x=0 temperature.

clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
figureDir = fullfile(scriptDir,'figures');
addpath(fullfile(fileparts(scriptDir),'Common_HeatTransfer'));
if ~exist(figureDir,'dir')
    mkdir(figureDir);
end

%% Data transcribed from Table 6.1
par.L = 1.0;                 % m
par.W = 1.0;                 % m
par.H = 1.0;                 % m
par.k = 386.0;               % W/(m K)
par.C = 383.1;               % J/(kg K)
par.rho = 8954.0;            % kg/m^3
par.Ts = 200.0;              % degC, x=0
par.h = 200.0;               % W/(m^2 K)
par.Tinf = 20.0;             % degC
par.Tini = 0.0;              % degC
par.Q = 0.0;                 % W/m^3; omitted from Table 6.1
par.dt = 100.0;              % s
par.theta = 0.5;             % Crank-Nicolson parameter
par.tEnd = 10000.0;          % s
par.boundaryCase = 'table_inferred'; % or 'printed_symmetric'

cfg.supportScale = 3.6;
cfg.nGaussDomain = 2;
cfg.nGaussBoundary = 3;

% Nine nodes per direction reproduce the chapter's 9x9x9 transient grid.
n = 9;
[K,M,f,nodes,dirichlet,supportWidth] = assemble_linear_cube_efgm(n,par,cfg);
C = assemble_dirichlet_rows(nodes,dirichlet,supportWidth);
g = par.Ts * ones(numel(dirichlet),1);

%% Steady EFGM solution
TsteadyCoef = solve_lmm(K,f,C,g);
Tsteady = eval_efgm_field(nodes,nodes,TsteadyCoef,supportWidth);

fprintf('\nCHAPTER 6: 3-D LINEAR CUBE - EFGM\n');
fprintf('Grid: %d x %d x %d = %d nodes\n', n, n, n, numel(Tsteady));
fprintf('Boundary interpretation: %s\n',par.boundaryCase);
fprintf('Steady range: %.6f to %.6f degC\n\n', min(Tsteady), max(Tsteady));

sampleXYZ = [ ...
    0.25 0.50 1.00; 0.25 0.50 0.50; 0.25 1.00 1.00; 0.25 1.00 0.00;
    0.50 0.50 1.00; 0.50 0.50 0.50; 0.50 1.00 1.00; 0.50 1.00 0.00;
    0.75 0.50 1.00; 0.75 0.50 0.50; 0.75 1.00 1.00; 0.75 1.00 0.00;
    1.00 0.50 1.00; 1.00 0.50 0.50; 1.00 1.00 1.00; 1.00 1.00 0.00];
femTable63 = [148.050; 163.590; 136.356; 152.080; ...
              117.840; 133.580; 107.177; 124.078; ...
               98.154; 112.060;  89.330; 104.834; ...
               86.355;  98.343;  78.930;  92.540];
Tsample = eval_efgm_field(sampleXYZ,nodes,TsteadyCoef,supportWidth);

fprintf('Steady benchmark (729-node Table 6.3 locations):\n');
fprintf(' x/L   y/W   z/H     EFGM       FEM    EFGM-FEM\n');
for q = 1:size(sampleXYZ,1)
    fprintf('%5.2f %5.2f %5.2f %9.3f %9.3f %10.3f\n', ...
        sampleXYZ(q,:),Tsample(q),femTable63(q),Tsample(q)-femTable63(q));
end

%% Transient EFGM solution
Tcoef = par.Tini * ones(size(TsteadyCoef));
At = M / par.dt + par.theta * K;
Bt = M / par.dt - (1-par.theta) * K;
Z = sparse(size(C,1),size(C,1));
Aug = [At,C';C,Z];

reportTimes = [500 1000 2000 3000 5000 10000];
profileLocations = [0.5 1.0; 0.5 0.5; 1.0 1.0; 1.0 0.5];
profiles = nan(n,numel(reportTimes),size(profileLocations,1));
centerHistory = nan(round(par.tEnd/par.dt)+1, 2);
centerHistory(1,:) = [0, eval_efgm_field([0.5 0.5 0.5],nodes,Tcoef,supportWidth)];

for step = 1:round(par.tEnd/par.dt)
    time = step * par.dt;
    rhs = Bt*Tcoef + f;
    sol = Aug \ [rhs; g];
    Tcoef = sol(1:numel(Tcoef));
    centerHistory(step+1,:) = [time, eval_efgm_field([0.5 0.5 0.5],nodes,Tcoef,supportWidth)];

    it = find(abs(reportTimes-time) < 0.5*par.dt, 1);
    if ~isempty(it)
        for location=1:size(profileLocations,1)
            query=[profileLocations(location,1)*ones(n,1), ...
                   profileLocations(location,2)*ones(n,1),linspace(0,1,n)'];
            profiles(:,it,location)=eval_efgm_field(query,nodes,Tcoef,supportWidth);
        end
    end
end

fprintf('\nTransient center temperature at t = %.0f s: %.6f degC\n', ...
    par.tEnd, centerHistory(end,2));

fig = figure('Name','Chapter 6 EFGM center history','Color','w');
plot(centerHistory(:,1), centerHistory(:,2), 'LineWidth', 1.5);
xlabel('Time, s'); ylabel('T(0.5,0.5,0.5), degC'); grid on;
title('Cube-center EFGM history');
save_png(fig,figureDir,'heat_transfer_3d_linear_center_history.png');

fig = figure('Name','Chapter 6 EFGM transient profiles','Color','w');
zeta = linspace(0,1,n);
for location=1:size(profileLocations,1)
    subplot(2,2,location); hold on;
    for it = 1:numel(reportTimes)
        plot(zeta,profiles(:,it,location),'LineWidth',1.2, ...
            'DisplayName',sprintf('t = %g s',reportTimes(it)));
    end
    xlabel('z/H'); ylabel('Temperature, degC'); grid on;
    title(sprintf('x/L=%.1f, y/W=%.1f',profileLocations(location,:)));
    legend('Location','best');
end
save_png(fig,figureDir,'heat_transfer_3d_linear_transient_profiles.png');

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

function [K,M,f,nodes,dirichlet,supportWidth] = assemble_linear_cube_efgm(n,par,cfg)
    [nodes,dirichlet] = cube_geometry(n,par);
    supportWidth = cfg.supportScale * [par.L/(n-1), par.W/(n-1), par.H/(n-1)];
    nNodes = size(nodes,1);
    K=sparse(nNodes,nNodes);
    M=sparse(nNodes,nNodes);
    f=zeros(nNodes,1);
    x=linspace(0,par.L,n); y=linspace(0,par.W,n); z=linspace(0,par.H,n);
    [gp,gw]=gauss_rule(cfg.nGaussDomain);

    for i=1:(n-1)
        for j=1:(n-1)
            for k3=1:(n-1)
                dx=x(i+1)-x(i); dy=y(j+1)-y(j); dz=z(k3+1)-z(k3);
                xc=0.5*(x(i)+x(i+1)); yc=0.5*(y(j)+y(j+1)); zc=0.5*(z(k3)+z(k3+1));
                jacobian=0.125*dx*dy*dz;
                for a=1:numel(gp)
                    for b=1:numel(gp)
                        for c=1:numel(gp)
                            xg=xc+0.5*dx*gp(a);
                            yg=yc+0.5*dy*gp(b);
                            zg=zc+0.5*dz*gp(c);
                            weight=gw(a)*gw(b)*gw(c)*jacobian;
                            [ids,phi,dphidx,dphidy,dphidz]=efgm_shape_3d(xg,yg,zg,nodes,supportWidth);
                            ph=phi(:); bx=dphidx(:); by=dphidy(:); bz=dphidz(:);
                            K(ids,ids)=K(ids,ids)+par.k*(bx*bx'+by*by'+bz*bz')*weight;
                            M(ids,ids)=M(ids,ids)+par.rho*par.C*(ph*ph')*weight;
                            f(ids)=f(ids)+par.Q*ph*weight;
                        end
                    end
                end
            end
        end
    end

    convectiveFaces = {'ymin','ymax'};
    if strcmpi(par.boundaryCase,'table_inferred')
        convectiveFaces = [convectiveFaces, {'xmax','zmax'}];
    elseif strcmpi(par.boundaryCase,'printed_symmetric')
        convectiveFaces = [convectiveFaces, {'zmin','zmax'}];
    else
        error('Chapter6:UnknownBoundaryCase','Unknown boundaryCase: %s',par.boundaryCase);
    end
    for iFace=1:numel(convectiveFaces)
        [Kc,Fc]=assemble_convection_face(nodes,n,par,supportWidth,cfg.nGaussBoundary,convectiveFaces{iFace});
        K=K+Kc; f=f+Fc;
    end
end

function [nodes,dirichlet] = cube_geometry(n,par)
    x=linspace(0,par.L,n); y=linspace(0,par.W,n); z=linspace(0,par.H,n);
    id=@(i,j,k3) i+(j-1)*n+(k3-1)*n*n;
    nodes=zeros(n^3,3);
    dirichlet=zeros(n*n,1);
    c=0;
    for k3=1:n
        for j=1:n
            for i=1:n
                node=id(i,j,k3);
                nodes(node,:)=[x(i),y(j),z(k3)];
                if i==1
                    c=c+1;
                    dirichlet(c)=node;
                end
            end
        end
    end
end

function [Kc,Fc] = assemble_convection_face(nodes,n,par,supportWidth,nGauss,faceName)
    Kc=sparse(size(nodes,1),size(nodes,1));
    Fc=zeros(size(nodes,1),1);
    x=linspace(0,par.L,n); y=linspace(0,par.W,n); z=linspace(0,par.H,n);
    [gp,gw]=gauss_rule(nGauss);
    for a=1:(n-1)
        for b=1:(n-1)
            for ig=1:numel(gp)
                for jg=1:numel(gp)
                    s=gp(ig); t=gp(jg);
                    switch lower(faceName)
                        case 'xmax'
                            dx1=y(a+1)-y(a); dx2=z(b+1)-z(b);
                            point=[par.L,0.5*(y(a)+y(a+1))+0.5*dx1*s,0.5*(z(b)+z(b+1))+0.5*dx2*t];
                        case 'ymin'
                            dx1=x(a+1)-x(a); dx2=z(b+1)-z(b);
                            point=[0.5*(x(a)+x(a+1))+0.5*dx1*s,0,0.5*(z(b)+z(b+1))+0.5*dx2*t];
                        case 'ymax'
                            dx1=x(a+1)-x(a); dx2=z(b+1)-z(b);
                            point=[0.5*(x(a)+x(a+1))+0.5*dx1*s,par.W,0.5*(z(b)+z(b+1))+0.5*dx2*t];
                        case 'zmin'
                            dx1=x(a+1)-x(a); dx2=y(b+1)-y(b);
                            point=[0.5*(x(a)+x(a+1))+0.5*dx1*s,0.5*(y(b)+y(b+1))+0.5*dx2*t,0];
                        case 'zmax'
                            dx1=x(a+1)-x(a); dx2=y(b+1)-y(b);
                            point=[0.5*(x(a)+x(a+1))+0.5*dx1*s,0.5*(y(b)+y(b+1))+0.5*dx2*t,par.H];
                        otherwise
                            error('Unknown face: %s',faceName);
                    end
                    weight=0.25*dx1*dx2*gw(ig)*gw(jg);
                    [ids,phi]=efgm_shape_3d(point(1),point(2),point(3),nodes,supportWidth);
                    ph=phi(:);
                    Kc(ids,ids)=Kc(ids,ids)+par.h*(ph*ph')*weight;
                    Fc(ids)=Fc(ids)+par.h*par.Tinf*ph*weight;
                end
            end
        end
    end
end

function C = assemble_dirichlet_rows(nodes,dirichlet,supportWidth)
    C=sparse(numel(dirichlet),size(nodes,1));
    for i=1:numel(dirichlet)
        node=dirichlet(i);
        [ids,phi]=efgm_shape_3d(nodes(node,1),nodes(node,2),nodes(node,3),nodes,supportWidth);
        C(i,ids)=phi(:).';
    end
end

function Tcoef = solve_lmm(A,b,C,g)
    Z=sparse(size(C,1),size(C,1));
    sol=[A,C';C,Z]\[b;g(:)];
    Tcoef=sol(1:size(A,1));
end

function values = eval_efgm_field(query,nodes,Tcoef,supportWidth)
    values=zeros(size(query,1),1);
    for q=1:size(query,1)
        [ids,phi]=efgm_shape_3d(query(q,1),query(q,2),query(q,3),nodes,supportWidth);
        values(q)=phi(:).'*Tcoef(ids);
    end
end

function [gp,gw] = gauss_rule(nGauss)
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

function heat_transfer_3d_nonlinear
%HEAT_TRANSFER_3D_NONLINEAR Solve a 3-D nonlinear heat-transfer benchmark using EFGM.
% Chapter 7 reconstruction with MLS shape functions, nonlinear Picard
% iteration, convection-boundary integration, and Lagrange multiplier
% enforcement of the prescribed x=0 temperature.

clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
figureDir = fullfile(scriptDir,'figures');
addpath(fullfile(fileparts(scriptDir),'Common_HeatTransfer'));
if ~exist(figureDir,'dir')
    mkdir(figureDir);
end

%% Data transcribed from Table 7.1
par.L = 1.0; par.W = 1.0; par.H = 1.0;           % m
par.k0 = 386.0;                                  % W/(m K)
par.beta1 = 1.0e-4;                              % 1/K
par.C0 = 383.1;                                  % J/(kg K)
par.beta2 = 1.0e-4;                              % 1/K
par.rho0 = 8954.0;                               % kg/m^3
par.beta3 = 1.0e-5;                              % 1/K
par.Ts = 200.0; par.h = 100.0; par.Tinf = 20.0; % degC, W/(m^2 K)
par.Tini = 0.0; par.dt = 100.0; par.tEnd = 10000.0;
par.Q = 0.0;                                     % W/m^3; omitted in scan
par.picardTol = 1.0e-8;
par.picardMax = 60;
par.relax = 1.0;
assert(abs(par.tEnd/par.dt-round(par.tEnd/par.dt))<1e-12, ...
    'tEnd must be an integer multiple of dt.');

cfg.supportScale = 4.0;
cfg.nGaussDomain = 2;
cfg.nGaussBoundary = 3;

% A 5x5x5 EFGM grid keeps the nonlinear transient practical while retaining
% all published sample coordinates: 0, 0.25, 0.50, 0.75, and 1.0.
n = 5;
[nodes,dirichlet,supportWidth] = cube_geometry(n,par,cfg);
C = assemble_dirichlet_rows(nodes,dirichlet,supportWidth);
g = par.Ts * ones(numel(dirichlet),1);
N = size(nodes,1);

%% Nonlinear steady EFGM solution
Tguess = par.Tinf*ones(N,1);
[TsteadyCoef, steadyIterations] = solve_steady_picard(Tguess,nodes,n,par,cfg, ...
    supportWidth,C,g);
Tsteady = eval_efgm_field(nodes,nodes,TsteadyCoef,supportWidth);

fprintf('\nCHAPTER 7: 3-D NONLINEAR CUBE - EFGM\n');
fprintf('Grid: %d x %d x %d = %d nodes\n',n,n,n,N);
fprintf('Unreported volumetric source set to Q = %.1f W/m^3.\n',par.Q);
fprintf('Steady Picard iterations: %d\n',steadyIterations);
fprintf('Steady range: %.6f to %.6f degC\n\n',min(Tsteady),max(Tsteady));

sampleXYZ = [0.25 0.50 1.00; 0.25 0.50 0.50; 0.25 1.00 1.00; ...
             0.50 0.50 1.00; 0.50 0.50 0.50; 0.50 1.00 1.00; ...
             0.75 0.50 1.00; 0.75 0.50 0.50; 0.75 1.00 1.00; ...
             1.00 0.50 1.00; 1.00 0.50 0.50; 1.00 1.00 1.00];
femTable72 = [164.506;171.970;157.503;141.312;148.780;134.341; ...
              125.622;132.360;119.343;116.463;122.600;110.741];
Tsample = eval_efgm_field(sampleXYZ,nodes,TsteadyCoef,supportWidth);

fprintf('Steady benchmark (Table 7.2 locations):\n');
fprintf(' x/L   y/W   z/H     EFGM       FEM    EFGM-FEM\n');
for q=1:size(sampleXYZ,1)
    fprintf('%5.2f %5.2f %5.2f %9.3f %9.3f %10.3f\n', ...
        sampleXYZ(q,:),Tsample(q),femTable72(q),Tsample(q)-femTable72(q));
end

%% Backward-Euler transient EFGM solution with Picard iteration
Tcoef = par.Tini*ones(N,1);
reportTimes = [500 1000 2000 3000 4000 10000];
assert(all(abs(reportTimes/par.dt-round(reportTimes/par.dt))<1e-12) && ...
       all(reportTimes<=par.tEnd),'Every report time must be reached exactly.');
profileLocations = [0.25 0.50; 0.50 1.00; 0.50 0.50; 0.75 1.00; 1.00 1.00];
profiles = nan(n,numel(reportTimes),size(profileLocations,1));
centerHistory = nan(round(par.tEnd/par.dt)+1,2);
iterationHistory = zeros(round(par.tEnd/par.dt),1);
centerHistory(1,:)=[0,eval_efgm_field([0.5 0.5 0.5],nodes,Tcoef,supportWidth)];

for step=1:round(par.tEnd/par.dt)
    Told=Tcoef; Titer=Told; converged=false;
    for iteration=1:par.picardMax
        [K,M,f]=assemble_cube_efgm(Titer,nodes,n,par,cfg,supportWidth);
        A=M/par.dt+K; rhs=(M/par.dt)*Told+f;
        Tnew=solve_lmm(A,rhs,C,g);
        Tnew=par.relax*Tnew+(1-par.relax)*Titer;
        residual=norm(Tnew-Titer,inf)/max(1,norm(Tnew,inf));
        Titer=Tnew;
        if residual<par.picardTol; converged=true; break; end
    end
    if ~converged
        error('Chapter7:PicardFailure', ...
            'Picard iteration failed at time %.1f s (relative change %.3e).', ...
            step*par.dt,residual);
    end
    Tcoef=Titer; iterationHistory(step)=iteration;
    time=step*par.dt;
    centerHistory(step+1,:)=[time,eval_efgm_field([0.5 0.5 0.5],nodes,Tcoef,supportWidth)];
    it=find(abs(reportTimes-time)<0.5*par.dt,1);
    if ~isempty(it)
        for location=1:size(profileLocations,1)
            query=[profileLocations(location,1)*ones(n,1), ...
                   profileLocations(location,2)*ones(n,1),linspace(0,1,n)'];
            profiles(:,it,location)=eval_efgm_field(query,nodes,Tcoef,supportWidth);
        end
    end
end

fprintf('\nTransient center temperature at t = %.0f s: %.6f degC\n', ...
    par.tEnd,centerHistory(end,2));
fprintf('Maximum Picard iterations in one time step: %d\n',max(iterationHistory));

fig = figure('Name','Chapter 7 nonlinear EFGM center history','Color','w');
plot(centerHistory(:,1),centerHistory(:,2),'LineWidth',1.5);
xlabel('Time, s'); ylabel('T(0.5,0.5,0.5), degC'); grid on;
title('Cube-center EFGM history');
save_png(fig,figureDir,'heat_transfer_3d_nonlinear_center_history.png');

fig = figure('Name','Chapter 7 nonlinear EFGM transient profiles','Color','w');
zeta=linspace(0,1,n);
for location=1:size(profileLocations,1)
    subplot(3,2,location); hold on;
    for it=1:numel(reportTimes)
        plot(zeta,profiles(:,it,location),'LineWidth',1.2, ...
            'DisplayName',sprintf('t = %g s',reportTimes(it)));
    end
    xlabel('z/H'); ylabel('Temperature, degC'); grid on;
    title(sprintf('x/L=%.2g, y/W=%.2g',profileLocations(location,:)));
    legend('Location','best');
end
save_png(fig,figureDir,'heat_transfer_3d_nonlinear_transient_profiles.png');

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

function [nodes,dirichlet,supportWidth] = cube_geometry(n,par,cfg)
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
    supportWidth=cfg.supportScale*[par.L/(n-1),par.W/(n-1),par.H/(n-1)];
end

function [Tcoef,iteration] = solve_steady_picard(Tcoef,nodes,n,par,cfg,supportWidth,C,g)
    converged=false;
    for iteration=1:par.picardMax
        [K,~,f]=assemble_cube_efgm(Tcoef,nodes,n,par,cfg,supportWidth);
        Tnew=solve_lmm(K,f,C,g);
        Tnew=par.relax*Tnew+(1-par.relax)*Tcoef;
        change=norm(Tnew-Tcoef,inf)/max(1,norm(Tnew,inf));
        Tcoef=Tnew;
        if change<par.picardTol; converged=true; break; end
    end
    if ~converged
        error('Chapter7:SteadyPicardFailure', ...
            'Steady Picard iteration failed (relative change %.3e).',change);
    end
end

function [K,M,f] = assemble_cube_efgm(Tcoef,nodes,n,par,cfg,supportWidth)
    nNodes=size(nodes,1);
    K=sparse(nNodes,nNodes); M=sparse(nNodes,nNodes); f=zeros(nNodes,1);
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
                            xg=xc+0.5*dx*gp(a); yg=yc+0.5*dy*gp(b); zg=zc+0.5*dz*gp(c);
                            weight=gw(a)*gw(b)*gw(c)*jacobian;
                            [ids,phi,dphidx,dphidy,dphidz]=efgm_shape_3d(xg,yg,zg,nodes,supportWidth);
                            ph=phi(:); Tgp=ph.'*Tcoef(ids);
                            kappa=par.k0*(1+par.beta1*Tgp);
                            rhoc=par.rho0*(1-par.beta3*Tgp)*par.C0*(1+par.beta2*Tgp);
                            if kappa<=0 || rhoc<=0
                                error('Chapter7:NonphysicalProperty','A temperature-dependent property is nonpositive.');
                            end
                            bx=dphidx(:); by=dphidy(:); bz=dphidz(:);
                            K(ids,ids)=K(ids,ids)+kappa*(bx*bx'+by*by'+bz*bz')*weight;
                            M(ids,ids)=M(ids,ids)+rhoc*(ph*ph')*weight;
                            f(ids)=f(ids)+par.Q*ph*weight;
                        end
                    end
                end
            end
        end
    end
    for iFace=1:numel({'xmax','ymin','ymax','zmin','zmax'})
        faces={'xmax','ymin','ymax','zmin','zmax'};
        [Kc,Fc]=assemble_convection_face(nodes,n,par,supportWidth,cfg.nGaussBoundary,faces{iFace});
        K=K+Kc; f=f+Fc;
    end
end

function [Kc,Fc] = assemble_convection_face(nodes,n,par,supportWidth,nGauss,faceName)
    Kc=sparse(size(nodes,1),size(nodes,1)); Fc=zeros(size(nodes,1),1);
    x=linspace(0,par.L,n); y=linspace(0,par.W,n); z=linspace(0,par.H,n);
    [gp,gw]=gauss_rule(nGauss);
    for a=1:(n-1)
        for b=1:(n-1)
            for ig=1:numel(gp)
                for jg=1:numel(gp)
                    s=gp(ig); t=gp(jg);
                    switch lower(faceName)
                        case 'xmax'
                            d1=y(a+1)-y(a); d2=z(b+1)-z(b);
                            point=[par.L,0.5*(y(a)+y(a+1))+0.5*d1*s,0.5*(z(b)+z(b+1))+0.5*d2*t];
                        case 'ymin'
                            d1=x(a+1)-x(a); d2=z(b+1)-z(b);
                            point=[0.5*(x(a)+x(a+1))+0.5*d1*s,0,0.5*(z(b)+z(b+1))+0.5*d2*t];
                        case 'ymax'
                            d1=x(a+1)-x(a); d2=z(b+1)-z(b);
                            point=[0.5*(x(a)+x(a+1))+0.5*d1*s,par.W,0.5*(z(b)+z(b+1))+0.5*d2*t];
                        case 'zmin'
                            d1=x(a+1)-x(a); d2=y(b+1)-y(b);
                            point=[0.5*(x(a)+x(a+1))+0.5*d1*s,0.5*(y(b)+y(b+1))+0.5*d2*t,0];
                        case 'zmax'
                            d1=x(a+1)-x(a); d2=y(b+1)-y(b);
                            point=[0.5*(x(a)+x(a+1))+0.5*d1*s,0.5*(y(b)+y(b+1))+0.5*d2*t,par.H];
                        otherwise
                            error('Unknown face: %s',faceName);
                    end
                    weight=0.25*d1*d2*gw(ig)*gw(jg);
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

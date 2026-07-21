function heat_transfer_moving_source
%HEAT_TRANSFER_MOVING_SOURCE Solve a moving Gaussian heat-source benchmark.
% Overset IEFG calculation on a thin 2-D plate using improved moving least
% squares (IMLS) shape functions and continuous-decomposition coupling
% (CDC) between a background grid and a moving patch grid.
%
% MATLAB R2020b+ is recommended. No toolboxes are required.

clc;

scriptDir = fileparts(mfilename('fullpath'));
figureDir = fullfile(scriptDir,'figures');
if ~exist(figureDir,'dir')
    mkdir(figureDir);
end

%% ----------------------- 0) Problem and numerics -----------------------
% Geometry (upper half of 100x50 mm plate)
Lx = 100.0;     % mm
Ly = 25.0;      % mm

% Material (Table 1)
k   = 0.025;          % W mm^-1 K^-1
cp  = 658.0;          % J kg^-1 K^-1
rho = 7.6e-6;         % kg mm^-3
T0  = 0.0;            % degC

% Heat source (Eqs. 15-16)
QT   = 62.83185;      % W, total power
r0   = 2.0;           % mm, set to 2.0, 0.2, or ~0 for near-point
u    = 2.0;           % mm/s along +x
ysrc = 0.0;           % mm, on the symmetry line

% Background (BG) nodes: coarse uniform grid (Fig. 4 and Table 1)
NxBG = 61; NyBG = 16; % 61x16
[Xbg,Ybg] = ndgrid(linspace(0,Lx,NxBG), linspace(0,Ly,NyBG));
Xbg = Xbg(:); Ybg = Ybg(:);
nBG = numel(Xbg);
hxBG = Lx/(NxBG-1); hyBG = Ly/(NyBG-1);
hBG  = 0.5*(hxBG+hyBG);

% Patch (PC) nodes: fine uniform block, width approximately 10h in x and y.
NxPC = 51; NyPC = 26;                     % 51x26 (paper)
Lpx  = 10*hBG; Lpy = 10*hBG;             % approximately 10h
dpx  = Lpx/(NxPC-1); dpy = Lpy/(NyPC-1);
% At t=0, the patch bottom edge lies on the symmetry line y=0.
yc0 = 0.0;
[Xpc0,Ypc0] = ndgrid(linspace(-0.5*Lpx,0.5*Lpx,NxPC),linspace(0,Lpy,NyPC));
Xpc0 = Xpc0(:); Ypc0 = Ypc0(:);
nPC  = numel(Xpc0);

% IMLS support width. The code uses supp/2 as the half width, so this gives a
% 2h half width and keeps boundary moment matrices nonsingular.
% BG: side approximately 2h; PC: side approximately 2*local spacing.
supportWidthScale = 4.0;
suppBG = supportWidthScale * [hxBG, hyBG];
suppPC = supportWidthScale * [dpx , dpy ];

% Penalty (Sec. 4.2): hp = 100*k*h^-2 with h = BG spacing
hp = 100.0 * k / (hBG^2);

% Quadrature
ngq   = 3;     % 3x3 Gauss per cell (Sec. 4)
ngl   = 6;     % 1D Gauss points per boundary edge for CDC

% Time stepping
% Choose dt so source travels <= 0.2h per step (stability tip)
dt = 0.2*hBG/u;
tf = 50.0;                  % s
nt = ceil(tf/dt);
dt = tf/nt;                 % exactly cover tf
fprintf('dt = %.5f s, nt = %d\n', dt, nt);

% CDC iteration tolerance
tolCDC   = 5e-4;            % L2 change on both immersed boundaries
maxItCDC = 20;
progressEvery = 25;

% Precompute BG domain matrices (constant in time; no source here)
fprintf('Assembling BG domain matrices...\n');
[CBG, KBG] = assemble_domain_mats(Xbg,Ybg, NxBG,NyBG, rho,cp,k, suppBG, ngq);

% Initial temperature fields
Tbg = T0*ones(nBG,1);
% Patch is assembled each step after rigid motion; initialize storage
Tpc_prev = T0*ones(nPC,1); % holder for omega = 0 logic

% Define CDC gap and boundary rectangles (distance approximately 2.5h).
gap = 2.5*hBG;
rectOuter = [ -0.5*Lpx, 0.0, Lpx, Lpy ];                 % Gamma_PC_to_BG
rectInner = [ -0.5*Lpx+0.5*gap, 0.5*gap, Lpx-gap, Lpy-gap ]; % Gamma_BG_to_PC

% Output samples: one frame per second, including t = 0.
tsave = 0:1:tf;   % s
ksave = round(tsave/dt);
gifFileName = 'moving_heat_source.gif';
gifDelay = 0.10;        % seconds per frame
nxp = 200; nyp = 100;
xPlot = linspace(0,Lx,nxp);
yPlot = linspace(0,Ly,nyp);
[xq,yq] = ndgrid(xPlot,yPlot);
Tframes = nan(nxp,nyp,numel(tsave));
Tframes(:,:,1) = T0;

%% ----------------------- 1) Time integration loop ----------------------
for it = 1:nt
    t  = it*dt;
    xs = u*t;  % source x-position
    % clamp PC center inside plate in x
    xc = min(max(xs, 0.5*Lpx), Lx-0.5*Lpx);
    yc = yc0;  % fixed
    xPrev = u*(t-dt);
    xcPrev = min(max(xPrev, 0.5*Lpx), Lx-0.5*Lpx);

    % Move PC nodes rigidly (ALE with rigid patch, Eq. (2))
    Xpc = Xpc0 + xc;  Ypc = Ypc0 + yc;

    % Patch advection velocity
    vpc = [(xc-xcPrev)/dt; 0]; % mm/s

    % Assemble PC domain matrices (C,K,A) and load from Q (Eqs. (8), (12), (14))
    if it == 1 || mod(it,progressEvery) == 0 || it == nt
        fprintf('t=%.2f s: assembling PC domain...\n', t);
    end
    [CPC, KPC, APC, FQpc] = assemble_domain_mats_PC(Xpc,Ypc, NxPC,NyPC, rho,cp,k, vpc, suppPC, ngq, ...
                                                    @(x,y) Qgauss(x,y,xs,ysrc,QT,r0));

    % CDC boundaries in global coords at this step
    GammaPC2BG = rect_to_polyline(rectOuter, xc,yc);  % Gamma_PC_to_BG
    GammaBG2PC = rect_to_polyline(rectInner, xc,yc);  % Gamma_BG_to_PC

    % Initialize CDC iteration
    omega = 0;
    Tbg_iter = Tbg;     % start from previous time level
    Tpc_iter = Tpc_prev;

    % Evaluate boundary traces holder for convergence check
    Tbg_line_prev = []; Tpc_line_prev = [];

    while true
        % Assemble CDC penalty and loads for both systems
        % BG system:
        if omega == 0
            Tpc_line = boundary_trace(GammaPC2BG,ngl,Xpc,Ypc,Tpc_iter,suppPC);
            Pbg = sparse(nBG,nBG); Fbg_hp = zeros(nBG,1);    % no CDC at =0
        else
            % Imposes T = Tbar_PC on Gamma_PC_to_BG (Eq. (3), last term).
            [Pbg, Fbg_hp, Tpc_line] = assemble_penalty_BG(Xbg,Ybg, suppBG, GammaPC2BG, ngl, hp, ...
                                            Xpc,Ypc,Tpc_iter, suppPC);
        end

        % PC system:
        % Imposes T = Tbar_BG on Gamma_BG_to_PC (Eq. (4), last term).
        [Ppc, Fpc_hp, Tbg_line] = assemble_penalty_PC(Xpc,Ypc, suppPC, GammaBG2PC, ngl, hp, ...
                                        Xbg,Ybg,Tbg_iter, suppBG);

        % Build backward-Euler systems (Eqs. 13-14).
        Lbg = (CBG/dt + KBG + Pbg);
        Rbg = (CBG/dt)*Tbg + Fbg_hp;  % no external flux; no Q in BG

        Lpc = (CPC/dt + (KPC - APC) + Ppc);
        Rpc = (CPC/dt)*Tpc_prev + FQpc + Fpc_hp;

        % Solve (use backslash; small to medium sparse)
        Tbg_new = Lbg \ Rbg;
        Tpc_new = Lpc \ Rpc;

        % Convergence check after >=1
        if omega >= 1
            % L2 norms along lines
            dBG = sqrt(sum((Tbg_line - Tbg_line_prev).^2));
            dPC = sqrt(sum((Tpc_line - Tpc_line_prev).^2));
            if (dBG + dPC) < tolCDC
                Tbg_iter = Tbg_new; Tpc_iter = Tpc_new;
                break;
            end
        end
        % Update and iterate
        Tbg_iter = Tbg_new; Tpc_iter = Tpc_new;
        Tbg_line_prev = Tbg_line; Tpc_line_prev = Tpc_line;
        omega = omega + 1;
        if omega > maxItCDC
            warning('CDC iteration hit maxIt at t=%.3f s', t);
            break;
        end
    end

    % Accept time step
    Tbg = Tbg_iter;
    Tpc_prev = Tpc_iter;

    % Store requested frames; they are rendered later with one shared scale.
    if any(it == ksave)
        saveIds = find(ksave==it);
        for kidx = saveIds(:).'
            Tframes(:,:,kidx) = stitched_temperature(xq,yq,Xbg,Ybg,Tbg, ...
                suppBG,Xpc,Ypc,Tpc_prev,suppPC,xc,yc,Lpx,Lpy);
        end
    end
end

render_saved_frames(xPlot,yPlot,Tframes,tsave,figureDir,gifFileName,gifDelay);

%% --------------------------- End of main -------------------------------

end


% ====================== Local functions start here ======================

function save_png(fig,figureDir,fileName)
target = fullfile(figureDir,fileName);
if exist('exportgraphics','file') == 2
    exportgraphics(fig,target,'Resolution',300);
else
    print(fig,target,'-dpng','-r300');
end
end

function Tq = stitched_temperature(xq,yq,Xbg,Ybg,Tbg,suppBG,Xpc,Ypc,Tpc,suppPC,xc,yc,Lpx,Lpy)
Tq = query_temperature(xq,yq,Xbg,Ybg,Tbg,suppBG);
maskPC = (xq>=xc-0.5*Lpx)&(xq<=xc+0.5*Lpx)&(yq>=yc)&(yq<=yc+Lpy);
TqPC = query_temperature(xq(maskPC),yq(maskPC),Xpc,Ypc,Tpc,suppPC);
Tq(maskPC) = TqPC;
end

function render_saved_frames(xPlot,yPlot,Tframes,tsave,figureDir,gifFileName,delayTime)
finiteValues = Tframes(isfinite(Tframes));
if isempty(finiteValues)
    error('No finite frame data available for GIF export.');
end
colorLimits = [min(finiteValues), max(finiteValues)];
if abs(diff(colorLimits)) < eps(max(abs(colorLimits)))
    colorLimits = colorLimits + [-1, 1];
end

gifPath = fullfile(figureDir,gifFileName);
fig = figure('Name','Moving heat source animation','Color','w');
for k = 1:numel(tsave)
    clf(fig);
    imagesc(xPlot,yPlot,Tframes(:,:,k).');
    axis xy equal tight;
    colormap(fig,jet(256));
    set(gca,'CLim',colorLimits);
    colorbar;
    xlabel('x [mm]');
    ylabel('y [mm]');
    title(sprintf('Temperature at t = %.0f s',tsave(k)));
    drawnow;

    timeTag = strrep(sprintf('%05.1f',tsave(k)),'.','p');
    pngName = sprintf('moving_heat_source_t_%ss.png',timeTag);
    save_png(fig,figureDir,pngName);
    append_png_to_gif(fullfile(figureDir,pngName),gifPath,k,delayTime);
end
close(fig);
end

function append_png_to_gif(pngPath,gifPath,frameIndex,delayTime)
[rgb,~,alpha] = imread(pngPath);
if ~isempty(alpha)
    rgb = apply_alpha_to_white(rgb,alpha);
end
[indexed,map] = rgb2ind(rgb,256);
if frameIndex == 1
    imwrite(indexed,map,gifPath,'gif','LoopCount',Inf,'DelayTime',delayTime);
else
    imwrite(indexed,map,gifPath,'gif','WriteMode','append','DelayTime',delayTime);
end
end

function rgb = apply_alpha_to_white(rgb,alpha)
alpha = double(alpha)/255;
rgb = uint8(double(rgb).*alpha + 255*(1-alpha));
end

function [C,K] = assemble_domain_mats(X,Y,Nx,Ny, rho,cp,k, supp, ngq)
% Assemble C = int rho*c*phi*phi dOmega and
% K = int k*grad(phi).grad(phi) dOmega over rectangular cells.
n = numel(X); C = sparse(n,n); K = sparse(n,n);
cells = make_cells(Nx,Ny,X,Y);
[xi,w] = gauss1D(ngq);
for c = 1:numel(cells)
    cx = cells(c).x; cy = cells(c).y;
    ex = cells(c).ex; ey = cells(c).ey;
    for a = 1:ngq
        for b = 1:ngq
            rx = xi(a); ry = xi(b);
            % map to physical
            xg = cx + 0.5*ex*rx;
            yg = cy + 0.5*ey*ry;
            J  = (0.5*ex)*(0.5*ey);
            wg = w(a)*w(b)*J;

            [ids,phi,dphidx,dphidy] = imls_phi_grad(xg,yg, X,Y, supp);
            if isempty(ids), continue; end
            % local contributions
            ph  = phi(:);
            dpx = dphidx(:);
            dpy = dphidy(:);
            % C
            CC = (rho*cp) * (ph*ph.') * wg;
            % K
            KK = k * ((dpx*dpx.') + (dpy*dpy.')) * wg;
            C(ids,ids) = C(ids,ids) + CC;
            K(ids,ids) = K(ids,ids) + KK;
        end
    end
end
end

function [C,K,A,FQ] = assemble_domain_mats_PC(X,Y,Nx,Ny, rho,cp,k, v, supp, ngq, Qfun)
% PC matrix also includes advection A = int rho*c*phi*(v.grad(phi)) dOmega.
n = numel(X); C = sparse(n,n); K = sparse(n,n); A = sparse(n,n); FQ = zeros(n,1);
cells = make_cells(Nx,Ny,X,Y);
[xi,w] = gauss1D(ngq);
for c = 1:numel(cells)
    cx = cells(c).x; cy = cells(c).y;
    ex = cells(c).ex; ey = cells(c).ey;
    for a = 1:ngq
        for b = 1:ngq
            rx = xi(a); ry = xi(b);
            xg = cx + 0.5*ex*rx;
            yg = cy + 0.5*ey*ry;
            J  = (0.5*ex)*(0.5*ey);
            wg = w(a)*w(b)*J;

            [ids,phi,dphidx,dphidy] = imls_phi_grad(xg,yg, X,Y, supp);
            if isempty(ids), continue; end
            ph  = phi(:);
            dpx = dphidx(:);
            dpy = dphidy(:);
            % C, K
            C(ids,ids) = C(ids,ids) + (rho*cp) * (ph*ph.') * wg;
            K(ids,ids) = K(ids,ids) + k * ((dpx*dpx.') + (dpy*dpy.')) * wg;
            % A
            vdotgrad = v(1)*dpx.' + v(2)*dpy.';
            A(ids,ids) = A(ids,ids) + (rho*cp) * (ph*vdotgrad) * wg;
            % Source
            qv = Qfun(xg,yg);
            FQ(ids) = FQ(ids) + ph*qv*wg;
        end
    end
end
end

function [P, Fhp, Tline] = assemble_penalty_BG(X,Y, supp, poly, ngl, hp, Xpc,Ypc,Tpc,suppPC)
% For BG system: impose T = Tbar_PC on Gamma_PC_to_BG.
n = numel(X); P = sparse(n,n); Fhp = zeros(n,1);
[segPts, segW] = polyline_gauss(poly, ngl);
Tline = zeros(size(segW));   % store trace for convergence check
for g = 1:numel(segW)
    xg = segPts(g,1); yg = segPts(g,2); wg = segW(g);
    % BG shapes
    [idsBG,phiBG] = imls_phi_only(xg,yg, X,Y, supp);
    if isempty(idsBG), continue; end
    % Trace from PC:
    Tbar = eval_temp_at(xg,yg, Xpc,Ypc,Tpc, suppPC);
    Tline(g) = Tbar;
    % Assemble penalty
    ph = phiBG(:);
    P(idsBG,idsBG)   = P(idsBG,idsBG) + hp * (ph*ph.') * wg;
    Fhp(idsBG)       = Fhp(idsBG)     + hp * ph * Tbar * wg;
end
end

function Tline = boundary_trace(poly,ngl,X,Y,T,supp)
[segPts, segW] = polyline_gauss(poly,ngl);
Tline = zeros(size(segW));
for g = 1:numel(segW)
    Tline(g) = eval_temp_at(segPts(g,1),segPts(g,2),X,Y,T,supp);
end
end

function [P, Fhp, Tline] = assemble_penalty_PC(X,Y, supp, poly, ngl, hp, Xbg,Ybg,Tbg,suppBG)
% For PC system: impose T = Tbar_BG on Gamma_BG_to_PC.
n = numel(X); P = sparse(n,n); Fhp = zeros(n,1);
[segPts, segW] = polyline_gauss(poly, ngl);
Tline = zeros(size(segW));
for g = 1:numel(segW)
    xg = segPts(g,1); yg = segPts(g,2); wg = segW(g);
    [idsPC,phiPC] = imls_phi_only(xg,yg, X,Y, supp);
    if isempty(idsPC), continue; end
    Tbar = eval_temp_at(xg,yg, Xbg,Ybg,Tbg, suppBG);
    Tline(g) = Tbar;
    ph = phiPC(:);
    P(idsPC,idsPC) = P(idsPC,idsPC) + hp * (ph*ph.') * wg;
    Fhp(idsPC)     = Fhp(idsPC)     + hp * ph * Tbar * wg;
end
end

function q = Qgauss(x,y,xs,ys, QT, r0)
% Gaussian surface source (Eqs. 15-16), per unit thickness.
if r0<=0
    % Near-point limit: regularize with tiny r0.
    r0 = 1e-6;
end
Q0 = QT/(pi*r0^2);
r2 = (x - xs).^2 + (y - ys).^2;
q  = Q0 .* exp(-r2/(r0^2));
end

function val = eval_temp_at(x,y, X,Y,T, supp)
[ids,phi] = imls_phi_only(x,y, X,Y, supp);
if isempty(ids), val = 0.0; else, val = phi(:).'*T(ids); end
end

function Tq = query_temperature(xq,yq, X,Y,T, supp)
% Evaluate MLS field on a grid of query points
Tq = zeros(size(xq));
for k = 1:numel(xq)
    Tq(k) = eval_temp_at(xq(k),yq(k), X,Y,T, supp);
end
end

% ------------------------- IMLS building blocks -------------------------
function [ids,phi,dphidx,dphidy] = imls_phi_grad(x,y, X,Y, supp)
% IMLS with bilinear basis [1 x y xy], square support, cubic-spline weights.
% Returns compact support set ids and shape + gradients at (x,y)
ids = find( abs(X-x) <= 0.5*supp(1) & abs(Y-y) <= 0.5*supp(2) );
if isempty(ids)
    phi=[]; dphidx=[]; dphidy=[]; return;
end
Xn = X(ids); Yn = Y(ids);

% 1-D cubic B-spline weights; tensor product for square support.
sx = abs((Xn - x)) / (0.5*supp(1)); % normalized half-width
sy = abs((Yn - y)) / (0.5*supp(2));
[wx, dwx] = w_cubic_bspline(sx);
[wy, dwy] = w_cubic_bspline(sy);
% product weight and derivatives
w  = wx .* wy;
% derivatives wrt x,y: chain rule with sign
sgnx = sign(x - Xn); sgnx(sgnx==0)=0; % zero at exact node
sgny = sign(y - Yn); sgny(sgny==0)=0;
dwdx = (dwx .* wy) .* (sgnx./(0.5*supp(1)));
dwdy = (wy .* dwy) .* (sgny./(0.5*supp(2)));

% Weighted MLS matrices (standard IMLS)
[Xs,Ys,xs,ys,dxsdx,dysdy] = scaled_coordinates(x,y,Xn,Yn,X,Y);
P = [ones(numel(Xn),1), Xs, Ys, Xs.*Ys];
px = [1; xs; ys; xs*ys];

W  = diag(w);
A  = P.'*(W*P);                 % m-by-m
Bx = P.'*diag(dwdx)*P;          % dA/dx
By = P.'*diag(dwdy)*P;          % dA/dy
B  = P.'*(W);                   % m-by-n

% Solve safely
AinvB = solve_mls(A,B);
Ainv = solve_mls(A,eye(size(A)));

% Shape: phi = p^T A^{-1} B.
phi_full = (px.'*Ainv*B);       % 1-by-n
phi = phi_full(:);

% Gradients:
% dphi = dp*A^{-1}B - p*A^{-1}(dA)A^{-1}B + p*A^{-1}dB.
dBdx = P.'*diag(dwdx);   % m-by-n
dBdy = P.'*diag(dwdy);   % m-by-n


% Scaled-coordinate gradient form.
% dphi = dp*A^{-1}B - p*A^{-1}(dA)A^{-1}B + p*A^{-1}dB.
dpx = [0; dxsdx; 0; ys*dxsdx];
dpy = [0; 0; dysdy; xs*dysdy];
dphidx = (dpx.'*AinvB - px.'*solve_mls(A,Bx*AinvB) + ...
          px.'*solve_mls(A,dBdx)).';
dphidy = (dpy.'*AinvB - px.'*solve_mls(A,By*AinvB) + ...
          px.'*solve_mls(A,dBdy)).';
end

function [ids,phi] = imls_phi_only(x,y, X,Y, supp)
% Shape only (faster)
ids = find( abs(X-x) <= 0.5*supp(1) & abs(Y-y) <= 0.5*supp(2) );
if isempty(ids), phi=[]; return; end
Xn = X(ids); Yn = Y(ids);
sx = abs((Xn - x)) / (0.5*supp(1));
sy = abs((Yn - y)) / (0.5*supp(2));
[wx, ~] = w_cubic_bspline(sx);
[wy, ~] = w_cubic_bspline(sy);
w  = wx .* wy;
[Xs,Ys,xs,ys] = scaled_coordinates(x,y,Xn,Yn,X,Y);
P = [ones(numel(Xn),1), Xs, Ys, Xs.*Ys];
px = [1; xs; ys; xs*ys];
W  = diag(w);
A  = P.'*(W*P);
B  = P.'*(W);
AinvB = solve_mls(A,B);
phi = (px.'*AinvB).';
end

function [Xs,Ys,xs,ys,dxsdx,dysdy] = scaled_coordinates(x,y,Xn,Yn,Xall,Yall)
x0 = min(Xall); y0 = min(Yall);
xScale = max(max(Xall)-x0, eps);
yScale = max(max(Yall)-y0, eps);
Xs = (Xn-x0)/xScale;
Ys = (Yn-y0)/yScale;
xs = (x-x0)/xScale;
ys = (y-y0)/yScale;
dxsdx = 1/xScale;
dysdy = 1/yScale;
end

function X = solve_mls(A,B)
rc = rcond(A);
if ~isfinite(rc) || rc < 1.0e-10
    lambda = 1.0e-10 * max(norm(A,'fro'),1.0);
    A = A + lambda*eye(size(A));
end
X = A \ B;
end

function [w, dw] = w_cubic_bspline(s)
% 1-D cubic B-spline (support s in [0,1]); derivative with respect to s.
w  = zeros(size(s));
dw = zeros(size(s));
i1 = (s>=0 & s<0.5);
w(i1)  = 2/3 - 4*s(i1).^2 + 4*s(i1).^3;
dw(i1) = -8*s(i1) + 12*s(i1).^2;
i2 = (s>=0.5 & s<=1);
w(i2)  = 4/3 - 4*s(i2) + 4*s(i2).^2 - (4/3)*s(i2).^3;
dw(i2) = -4 + 8*s(i2) - 4*s(i2).^2;
% outside support: zero
end

% ----------------------- cells, quadrature, geometry --------------------
function cells = make_cells(Nx,Ny,X,Y)
% Axisaligned rectangular cells between node lines
cells = repmat(struct('x',0,'y',0,'ex',0,'ey',0), (Nx-1)*(Ny-1), 1);
idx = 0;
for j = 1:Ny-1
    for i = 1:Nx-1
        idx = idx + 1;
        % nodes (i,j) and (i+1,j+1)
        k11 = i + (j-1)*Nx;
        k21 = (i+1) + (j-1)*Nx;
        k12 = i + j*Nx;
        k22 = (i+1) + j*Nx;
        xL = min([X(k11),X(k12)]); xR = max([X(k21),X(k22)]);
        yB = min([Y(k11),Y(k21)]); yT = max([Y(k12),Y(k22)]);
        cells(idx).x  = 0.5*(xL+xR);
        cells(idx).y  = 0.5*(yB+yT);
        cells(idx).ex = (xR-xL);
        cells(idx).ey = (yT-yB);
    end
end
end

function [xi,w] = gauss1D(n)
switch n
    case 1
        xi = 0; w = 2;
    case 2
        xi = [-1 1]/sqrt(3); w = [1 1];
    case 3
        xi = [-sqrt(3/5), 0, sqrt(3/5)];
        w  = [5/9, 8/9, 5/9];
    case 4
        xi = sqrt(3/7+2/7*sqrt(6/5))*[-1 1];
        xi = sort([xi, -xi]);
        w  = [ (18 - sqrt(30))/36, (18 + sqrt(30))/36, (18 + sqrt(30))/36, (18 - sqrt(30))/36 ];
    case 6
        xi = [-0.932469514203152, -0.661209386466265, -0.238619186083197, ...
               0.238619186083197,  0.661209386466265,  0.932469514203152];
        w = [0.171324492379170, 0.360761573048139, 0.467913934572691, ...
             0.467913934572691, 0.360761573048139, 0.171324492379170];
    otherwise
        error('Unsupported Gauss rule order: %d', n);
end
end

function poly = rect_to_polyline(rect, xc,yc)
% rect = [x0,y0,w,h] (local, x right, y up). Return 5-point closed polyline.
x0 = rect(1)+xc; y0 = rect(2)+yc; w = rect(3); h = rect(4);
poly = [x0,y0;
        x0+w,y0;
        x0+w,y0+h;
        x0,y0+h;
        x0,y0];
end

function [pts,wg] = polyline_gauss(poly, ngl)
% Piecewise Gauss along polyline segments
[gl,wl] = gauss1D(ngl);
M = size(poly,1)-1;
pts = zeros(M*ngl,2); wg = zeros(M*ngl,1);
k=0;
for m=1:M
    p0 = poly(m,:); p1 = poly(m+1,:);
    seg = p1 - p0;
    L   = hypot(seg(1),seg(2));
    t0 = p0; dir = seg / L;
    for a=1:ngl
        k = k+1;
        s  = 0.5*(gl(a)+1)*L;       % 0..L
        pts(k,:) = t0 + s*dir;
        wg(k)    = wl(a) * (0.5*L); % Jacobian
    end
end
end

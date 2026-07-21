function [ids, phi, dphidx, dphidy, dphidz] = efgm_shape_3d(x, y, z, nodes, supportWidth)
%EFGM_SHAPE_3D Evaluate 3-D IMLS shape functions and gradients.
% The basis is trilinear in scaled coordinates:
% [1, x, y, z, x*y, x*z, y*z, x*y*z]^T.

sxw = supportWidth(1);
syw = supportWidth(2);
szw = supportWidth(3);
ids = find(abs(nodes(:,1) - x) <= 0.5*sxw & ...
           abs(nodes(:,2) - y) <= 0.5*syw & ...
           abs(nodes(:,3) - z) <= 0.5*szw);
if isempty(ids)
    phi = [];
    dphidx = [];
    dphidy = [];
    dphidz = [];
    return;
end

Xn = nodes(ids,1);
Yn = nodes(ids,2);
Zn = nodes(ids,3);

sx = abs(Xn - x) / (0.5*sxw);
sy = abs(Yn - y) / (0.5*syw);
sz = abs(Zn - z) / (0.5*szw);
[wx, dwxds] = cubic_bspline_weight(sx);
[wy, dwyds] = cubic_bspline_weight(sy);
[wz, dwzds] = cubic_bspline_weight(sz);
w = wx .* wy .* wz;

sgnx = sign(x - Xn);
sgny = sign(y - Yn);
sgnz = sign(z - Zn);
sgnx(sgnx == 0) = 0;
sgny(sgny == 0) = 0;
sgnz(sgnz == 0) = 0;
dwdx = (dwxds .* wy .* wz) .* (sgnx / (0.5*sxw));
dwdy = (wx .* dwyds .* wz) .* (sgny / (0.5*syw));
dwdz = (wx .* wy .* dwzds) .* (sgnz / (0.5*szw));

x0 = min(nodes(:,1)); y0 = min(nodes(:,2)); z0 = min(nodes(:,3));
xScale = max(max(nodes(:,1)) - x0, eps);
yScale = max(max(nodes(:,2)) - y0, eps);
zScale = max(max(nodes(:,3)) - z0, eps);
Xs = (Xn - x0) / xScale;
Ys = (Yn - y0) / yScale;
Zs = (Zn - z0) / zScale;
xs = (x - x0) / xScale;
ys = (y - y0) / yScale;
zs = (z - z0) / zScale;
dxsdx = 1 / xScale;
dysdy = 1 / yScale;
dzsdz = 1 / zScale;

P = [ones(numel(Xn),1), Xs, Ys, Zs, Xs.*Ys, Xs.*Zs, Ys.*Zs, Xs.*Ys.*Zs];
p = [1; xs; ys; zs; xs*ys; xs*zs; ys*zs; xs*ys*zs];
dpdx = [0; dxsdx; 0; 0; ys*dxsdx; zs*dxsdx; 0; ys*zs*dxsdx];
dpdy = [0; 0; dysdy; 0; xs*dysdy; 0; zs*dysdy; xs*zs*dysdy];
dpdz = [0; 0; 0; dzsdz; 0; xs*dzsdz; ys*dzsdz; xs*ys*dzsdz];

W = diag(w);
A = P.' * (W * P);
B = P.' * W;
dAdx = P.' * diag(dwdx) * P;
dAdy = P.' * diag(dwdy) * P;
dAdz = P.' * diag(dwdz) * P;
dBdx = P.' * diag(dwdx);
dBdy = P.' * diag(dwdy);
dBdz = P.' * diag(dwdz);

AinvB = solve_mls(A, B);
phi = (p.' * AinvB).';
dphidx = (dpdx.' * AinvB - p.' * solve_mls(A, dAdx * AinvB) + ...
          p.' * solve_mls(A, dBdx)).';
dphidy = (dpdy.' * AinvB - p.' * solve_mls(A, dAdy * AinvB) + ...
          p.' * solve_mls(A, dBdy)).';
dphidz = (dpdz.' * AinvB - p.' * solve_mls(A, dAdz * AinvB) + ...
          p.' * solve_mls(A, dBdz)).';

end

function [w, dw] = cubic_bspline_weight(s)
w = zeros(size(s));
dw = zeros(size(s));

i1 = (s >= 0 & s < 0.5);
w(i1) = 2/3 - 4*s(i1).^2 + 4*s(i1).^3;
dw(i1) = -8*s(i1) + 12*s(i1).^2;

i2 = (s >= 0.5 & s <= 1);
w(i2) = 4/3 - 4*s(i2) + 4*s(i2).^2 - (4/3)*s(i2).^3;
dw(i2) = -4 + 8*s(i2) - 4*s(i2).^2;
end

function X = solve_mls(A, B)
rc = rcond(A);
if ~isfinite(rc) || rc < 1.0e-11
    A = A + 1.0e-10 * max(norm(A,'fro'),1.0) * eye(size(A));
end
X = A \ B;
end

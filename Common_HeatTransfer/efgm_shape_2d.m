function [ids, phi, dphidx, dphidy] = efgm_shape_2d(x, y, nodes, supportWidth)
%EFGM_SHAPE_2D Evaluate 2-D IMLS shape functions and gradients.
% The basis is p = [1, x, y, x*y]^T in scaled coordinates. supportWidth is
% [width_x, width_y], and each support half-width is width/2.

sxw = supportWidth(1);
syw = supportWidth(2);
ids = find(abs(nodes(:,1) - x) <= 0.5*sxw & ...
           abs(nodes(:,2) - y) <= 0.5*syw);
if isempty(ids)
    phi = [];
    dphidx = [];
    dphidy = [];
    return;
end

Xn = nodes(ids,1);
Yn = nodes(ids,2);

sx = abs(Xn - x) / (0.5*sxw);
sy = abs(Yn - y) / (0.5*syw);
[wx, dwxds] = cubic_bspline_weight(sx);
[wy, dwyds] = cubic_bspline_weight(sy);
w = wx .* wy;

sgnx = sign(x - Xn);
sgny = sign(y - Yn);
sgnx(sgnx == 0) = 0;
sgny(sgny == 0) = 0;
dwdx = (dwxds .* wy) .* (sgnx / (0.5*sxw));
dwdy = (wx .* dwyds) .* (sgny / (0.5*syw));

x0 = min(nodes(:,1)); y0 = min(nodes(:,2));
xScale = max(max(nodes(:,1)) - x0, eps);
yScale = max(max(nodes(:,2)) - y0, eps);
Xs = (Xn - x0) / xScale;
Ys = (Yn - y0) / yScale;
xs = (x - x0) / xScale;
ys = (y - y0) / yScale;
dxsdx = 1 / xScale;
dysdy = 1 / yScale;

P = [ones(numel(Xn),1), Xs, Ys, Xs.*Ys];
p = [1; xs; ys; xs*ys];
dpdx = [0; dxsdx; 0; ys*dxsdx];
dpdy = [0; 0; dysdy; xs*dysdy];

W = diag(w);
A = P.' * (W * P);
B = P.' * W;
dAdx = P.' * diag(dwdx) * P;
dAdy = P.' * diag(dwdy) * P;
dBdx = P.' * diag(dwdx);
dBdy = P.' * diag(dwdy);

AinvB = solve_mls(A, B);
phi = (p.' * AinvB).';
dphidx = (dpdx.' * AinvB - p.' * solve_mls(A, dAdx * AinvB) + ...
          p.' * solve_mls(A, dBdx)).';
dphidy = (dpdy.' * AinvB - p.' * solve_mls(A, dAdy * AinvB) + ...
          p.' * solve_mls(A, dBdy)).';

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

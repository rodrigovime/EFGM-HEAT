function [ids, phi, dphidx] = efgm_shape_1d(x, nodes, supportWidth)
%EFGM_SHAPE_1D Evaluate compact-support 1-D MLS shape functions.
% The basis is p = [1, x_scaled]^T. supportWidth may be a scalar or one
% value per node. The support interval is centered at each node and has
% half-width supportWidth/2.

nodes = nodes(:);
if isscalar(supportWidth)
    supportWidth = supportWidth * ones(size(nodes));
else
    supportWidth = supportWidth(:);
end

halfWidth = 0.5 * supportWidth;
ids = find(abs(nodes - x) <= halfWidth);
if isempty(ids)
    phi = [];
    dphidx = [];
    return;
end

xn = nodes(ids);
hw = halfWidth(ids);
s = abs(xn - x) ./ hw;
[w, dwds] = cubic_bspline_weight(s);

sgn = sign(x - xn);
sgn(sgn == 0) = 0;
dwdx = dwds .* (sgn ./ hw);

x0 = min(nodes);
xScale = max(max(nodes) - x0, eps);
xs = (x - x0) / xScale;
Xn = (xn - x0) / xScale;
dxsdx = 1 / xScale;

P = [ones(numel(xn),1), Xn];
p = [1; xs];
dpdx = [0; dxsdx];

W = diag(w);
A = P.' * (W * P);
B = P.' * W;
dAdx = P.' * diag(dwdx) * P;
dBdx = P.' * diag(dwdx);

AinvB = solve_mls(A, B);
phi = (p.' * AinvB).';
dphidx = (dpdx.' * AinvB - p.' * solve_mls(A, dAdx * AinvB) + ...
          p.' * solve_mls(A, dBdx)).';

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

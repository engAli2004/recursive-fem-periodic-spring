function [XY, EL] = makeMesh(N, P)
%MAKEMESH  Structured mesh of N cells in a row.
%  A grid of h x h squares covers the spring; a square is kept when its centre
%  lies inside the material (left foot, left beam, bridge, right beam, right foot).
%  XY(n,:) = [x y] of node n,   EL(e,:) = the 4 nodes of element e (anticlockwise)
w = P.w; g = P.g; H = P.H; Lc = P.Lc; h = P.h;
reg = [0          g/2          0    w;      % left foot   [x1 x2 y1 y2]
       g/2        g/2+w        0    H;      % left beam
       g/2+w      g/2+w+g      H-w  H;      % bridge
       g/2+w+g    g/2+2*w+g    0    H;      % right beam
       g/2+2*w+g  Lc           0    w];     % right foot
nx = round(N*Lc/h);   ny = round(H/h);
[I, J] = ndgrid(0:nx-1, 0:ny-1);
xc = (I(:) + 0.5)*h;   yc = (J(:) + 0.5)*h;   xl = mod(xc, Lc);   % position inside its own cell
keep = false(size(xc));
for k = 1:size(reg, 1)
    keep = keep | (xl > reg(k,1) & xl < reg(k,2) & yc > reg(k,3) & yc < reg(k,4));
end
i = I(keep);   j = J(keep);
gid = @(a, b) a*(ny+1) + b + 1;                      % number of a grid point
corners = [gid(i,j) gid(i+1,j) gid(i+1,j+1) gid(i,j+1)];
[used, ~, newId] = unique(corners(:));               % keep only the grid points that are used
EL = reshape(newId, [], 4);
gi = floor((used-1)/(ny+1));   gj = mod(used-1, ny+1);
XY = [gi*h gj*h];
end

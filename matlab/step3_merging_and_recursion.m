%% =========================================================================
%  STEP 3 (TASKS 5 AND 7) - MERGING CELLS AND RECURSION UP TO THE ENTIRE DOMAIN
%  Block A (left) and block B (right) are both 12 x 12 = [L | R]
%  (L = left edge, R = right edge, 3 nodes x (x, y) = 6 DOFs each).
%  A's right edge = B's left edge = interface I (no external load).
%           L         I              R
%      L [  A_LL      A_LR            0    ] [U_L]   [F_L]
%      I [  A_RL   A_RR + B_LL       B_LR  ] [U_I] = [ 0 ]     (18 x 18)
%      R [   0        B_RL           B_RR  ] [U_R]   [F_R]
%  Condensing I gives the merged block D (12 x 12):
%      M = A_RR + B_LL
%      D_LL = A_LL - A_LR M^-1 A_RL     D_LR = -A_LR M^-1 B_LR     D_RR = B_RR - B_RL M^-1 B_LR
%  The interface can be recovered afterwards:  U_I = -M^-1 (A_RL U_L + B_LR U_R)
%  Recursion:  K1 = Kc,  K2 = merge(K1, K1),  K4 = merge(K2, K2), ...  (always 12 x 12)
%  Solution:   left edge clamped -> K_RR U_R = F_R (6 x 6),  wall reactions R_L = K_LR U_R
%
%  PART 1 - MERGING TWO CELLS
%    3A  Assembly of two cells (18 x 18)      3B  Interface stiffness M
%    3C  Condensation of the interface        3D  Properties of the merged block
%    3E  Simple check: two springs            3F  Two-cell spring: solution vs full FE and Abaqus
%    3G  Recovery of the eliminated interface vs full FE and Abaqus
%  PART 2 - RECURSION UP TO THE ENTIRE DOMAIN
%    3H  Recursion 1 -> 2 -> 4: the matrices at each level
%    3I  Solution for N = 1, 2, 4 vs full FE and Abaqus (every edge DOF and reaction)
%    3J  Entire domain N = 4: displacements of ALL cell edges recovered vs Abaqus
%    3K  Equilibrium                          3L  Axial stiffness vs N (springs in series)
%    3M  Number of merges up to 1024 cells    3N  Figures
%  This file runs on its own: all the functions it needs are at the bottom.
%  Abaqus files (only to compare), next to it or in a folder abaqus_files:
%  CellK.inp, SingleCellCAE.rpt, Spring_N2.inp/.rpt, Spring_N4.inp/.rpt
%  Units: mm, N, MPa
%  =========================================================================
clear; clc; close all;
P = projectData();
[K, ~, ~, bDof] = cellMatrix(P);
Kc = condense(K, bDof);                      % one cell, 12 x 12 (step 2)
l = 1:6;   r = 7:12;
lab = {'bottom x', 'bottom y', 'middle x', 'middle y', 'top x   ', 'top y   '};
sep = repmat('=', 1, 86);
abq = {'CellK.inp', 'SingleCellCAE.rpt';      % N = 1
       'Spring_N2.inp', 'Spring_N2.rpt';      % N = 2
       'Spring_N4.inp', 'Spring_N4.rpt'};     % N = 4

fprintf('%s\n PART 1 - MERGING TWO CELLS\n%s\n', sep, sep);
%% 3A - ASSEMBLY OF TWO CELLS (18 DOFs: L, I, R)
A = Kc;   B = Kc;                            % two identical cells
iL = 1:6;   iI = 7:12;   iR = 13:18;
K18 = zeros(18);
K18([iL iI], [iL iI]) = K18([iL iI], [iL iI]) + A;     % block A sits on L and I
K18([iI iR], [iI iR]) = K18([iI iR], [iI iR]) + B;     % block B sits on I and R
fprintf('3A  Two cells assembled: %d x %d  (left edge L: DOFs 1-6, interface I: 7-12, right edge R: 13-18)\n', size(K18));
fprintf('    No coupling between L and R before condensation: max |K18(L,R)| = %g\n\n', max(max(abs(K18(iL,iR)))));

%% 3B - INTERFACE STIFFNESS M = A_RR + B_LL
M = A(r,r) + B(l,l);
fprintf('3B  Interface stiffness M = A_RR + B_LL (6 x 6) [N/mm]\n');
disp(round(M, 1));
fprintf('    Diagonal: A_RR %.1f + B_LL %.1f = M %.1f  (first entry)\n\n', A(7,7), B(1,1), M(1,1));

%% 3C - CONDENSATION OF THE INTERFACE I
K2a = condense(K18, [iL iR]);                % general formula, as in step 2
K2  = mergeBlocks(A, B);                     % the merge formulas (paper eqs 8-9)
d   = relDiff(K2, K2a);
fprintf('3C  Merged block D = [D_LL D_LR; D_RL D_RR]: %d x %d (only the outer edges remain)\n', size(K2));
disp(round(K2, 1));
fprintf('    Merge formulas vs general condensation: %.1e  ->  %s\n\n', d, passFail(d, 1e-10));

%% 3D - PROPERTIES OF THE MERGED BLOCK
ev = eig(K2);
fprintf('3D  Merged block: symmetry error %.1e, zero eigenvalues (rigid-body modes) %d\n', ...
        norm(K2 - K2', 'fro')/norm(K2, 'fro'), sum(abs(ev) < 1e-8*max(abs(ev))));
fprintf('    Same size as one cell (12 x 12): it can be merged again\n\n');

%% 3E - SIMPLE CHECK: one spring k merged with itself must give k/2 (springs in series)
k = 10;   S1 = k*[1 -1; -1 1];
kMerged = S1(1,1) - S1(1,2) * (1/(S1(2,2) + S1(1,1))) * S1(2,1);
fprintf('3E  Two springs k = %g in series: merge formula gives %g (expected k/2 = %g)\n\n', k, kMerged, k/2);

%% 3F - TWO-CELL SPRING: SOLUTION vs FULL MATLAB MODEL AND ABAQUS
uR2 = K2(r,r) \ P.FR;                        % 6 x 6 system: right-edge displacements
RL2 = K2(l,r) * uR2;                         % wall reactions (U_L = 0)
S2  = fullFEM(2, P);                         % full 2-cell model (291 nodes), MATLAB
[UA2, RA2] = abaqusNodal(abq{2,1}, abq{2,2}, S2.XY);    % Abaqus at every node
L0 = edgeNodes(S2.XY, 0);   R12 = edgeNodes(S2.XY, 2*P.Lc);
uRA2 = reshape(UA2(R12,:)', [], 1);   RLA2 = reshape(RA2(L0,:)', [], 1);
fprintf('3F  Two cells: left edge clamped, 3 nodal forces on the right edge (x = %g mm)\n', 2*P.Lc);
fprintf('    Right-edge displacements [mm]\n');
fprintf('               merged 6x6   full FE (291 nodes)   Abaqus\n');
for m = 1:6
    fprintf('    %s  %11.7f   %11.7f        %11.7f\n', lab{m}, uR2(m), S2.uR(m), uRA2(m));
end
fprintf('    Wall reactions [N]\n');
fprintf('               merged 6x6   full FE               Abaqus\n');
for m = 1:6
    fprintf('    %s  %11.5f   %11.5f        %11.5f\n', lab{m}, RL2(m), S2.RL(m), RLA2(m));
end
fprintf('    Merged vs full FE: %.1e (%s)   Merged vs Abaqus: U %.1e, reactions %.1e (%s)\n\n', ...
        relDiff(uR2, S2.uR), passFail(relDiff(uR2, S2.uR), 1e-8), relDiff(uR2, uRA2), relDiff(RL2, RLA2), ...
        passFail(max(relDiff(uR2, uRA2), relDiff(RL2, RLA2)), 1e-4));

%% 3G - RECOVERY OF THE ELIMINATED INTERFACE (x = 6 mm)
uI2 = recoverInterface(A, B, zeros(6,1), uR2);           % U_I = -M^-1 (A_RL U_L + B_LR U_R)
I6  = edgeNodes(S2.XY, P.Lc);
uIF = S2.U(nodeDofs(I6));   uIA = reshape(UA2(I6,:)', [], 1);
fprintf('3G  Interface between the two cells (x = %g mm), recovered from the edges [mm]\n', P.Lc);
fprintf('               recovered    full FE        Abaqus\n');
for m = 1:6
    fprintf('    %s  %11.7f  %11.7f   %11.7f\n', lab{m}, uI2(m), uIF(m), uIA(m));
end
fprintf('    Recovered vs full FE: %.1e (%s)   vs Abaqus: %.1e (%s)\n\n', relDiff(uI2, uIF), passFail(relDiff(uI2, uIF), 1e-8), ...
        relDiff(uI2, uIA), passFail(relDiff(uI2, uIA), 1e-4));

fprintf('%s\n PART 2 - RECURSION UP TO THE ENTIRE DOMAIN\n%s\n', sep, sep);
%% 3H - RECURSION 1 -> 2 -> 4: THE MATRICES AT EACH LEVEL
Klev = {Kc};   Nlev = 1;
fprintf('3H  Level   cells   matrix   first diagonal entry   zero eigenvalues\n');
fprintf('     K1      %3d     %2dx%-2d    %12.1f N/mm        %d\n', 1, size(Kc), Kc(1,1), sum(abs(eig(Kc)) < 1e-8*max(abs(eig(Kc)))));
for lev = 2:3
    Kn = mergeBlocks(Klev{end}, Klev{end});
    Klev{end+1} = Kn;   Nlev(end+1) = 2*Nlev(end);
    ev = eig(Kn);
    fprintf('     K%-2d     %3d     %2dx%-2d    %12.1f N/mm        %d   = merge(K%d, K%d)\n', ...
            Nlev(end), Nlev(end), size(Kn), Kn(1,1), sum(abs(ev) < 1e-8*max(abs(ev))), Nlev(end-1), Nlev(end-1));
end
fprintf('    The matrix never grows: the whole spring is always described by its first and last edges\n\n');

%% 3I - SOLUTION FOR N = 1, 2, 4 vs FULL MATLAB MODEL AND ABAQUS
fprintf('3I  Every right-edge displacement [mm] and wall reaction [N]\n');
res = struct([]);
for c = 1:3
    N = Nlev(c);   KN = Klev{c};
    uR = KN(r,r) \ P.FR;   RL = KN(l,r) * uR;
    S  = fullFEM(N, P);
    [uRA, RLA] = abaqusEdges(abq{c,1}, abq{c,2}, N, P);
    fprintf('    N = %d  (full model: %d nodes, %d DOFs;  recursive: 6 unknowns)\n', N, S.nNode, 2*S.nNode);
    fprintf('               U recursive  U full FE    U Abaqus      R recursive  R full FE   R Abaqus\n');
    for m = 1:6
        fprintf('    %s  %11.7f  %11.7f  %11.7f    %10.5f  %10.5f  %10.5f\n', lab{m}, uR(m), S.uR(m), uRA(m), RL(m), S.RL(m), RLA(m));
    end
    dF = relDiff(uR, S.uR);   dA = relDiff([uR; RL], [uRA; RLA]);
    fprintf('    vs full FE: %.1e (%s)   vs Abaqus: %.1e (%s)\n\n', dF, passFail(dF, 1e-8), dA, passFail(dA, 1e-4));
    res(c).N = N;  res(c).uR = uR;  res(c).RL = RL;  res(c).uRA = uRA;  res(c).dF = dF;  res(c).dA = dA;
end

%% 3J - ENTIRE DOMAIN N = 4: DISPLACEMENTS OF ALL CELL EDGES, RECOVERED
%  K4 = merge(K2, K2): its interface is at x = 12;  K2 = merge(Kc, Kc): interfaces at x = 6 and x = 18
z   = zeros(6,1);
u24 = res(3).uR;                                          % right end, from the 6 x 6 solution
u12 = recoverInterface(Klev{2}, Klev{2}, z,   u24);       % middle of the spring
u6  = recoverInterface(Kc, Kc, z,   u12);                 % inside the left half
u18 = recoverInterface(Kc, Kc, u12, u24);                 % inside the right half
S4  = fullFEM(4, P);
UA4 = abaqusNodal(abq{3,1}, abq{3,2}, S4.XY);
xs = [0 6 12 18 24];   ue = {z, u6, u12, u18, u24};
fprintf('3J  N = 4: displacements of every cell edge (bottom node), recovered from the 6 x 6 solution\n');
fprintf('    x [mm]   U1 recursive  U1 Abaqus     U2 recursive  U2 Abaqus     vs full FE   vs Abaqus\n');
dJ = zeros(1, numel(xs));
for m = 1:numel(xs)
    nE = edgeNodes(S4.XY, xs(m));
    uF = S4.U(nodeDofs(nE));   uA = reshape(UA4(nE,:)', [], 1);   u = ue{m};
    if m == 1
        dFm = max(abs(u - uF));   dAm = max(abs(u - uA));          % clamped edge: all zero
    else
        dFm = relDiff(u, uF);     dAm = relDiff(u, uA);
    end
    dJ(m) = dAm;
    fprintf('    %5.0f   %11.7f   %11.7f   %11.7f   %11.7f    %8.1e    %8.1e\n', xs(m), u(1), uA(1), u(2), uA(2), dFm, dAm);
end
fprintf('    All edges vs Abaqus: %s\n\n', passFail(max(dJ(2:end)), 1e-4));

%% 3K - EQUILIBRIUM: wall reactions balance the applied load
y = [0; 0.5; 1];                                      % heights of the 3 edge nodes
fprintf('3K  Equilibrium (moments about the centre of the wall, (0, 0.5))\n');
fprintf('     N   sum RF1 [N]  sum RF2 [N]   wall moment   applied moment [N.mm]\n');
for c = 1:numel(res)
    RL = res(c).RL;   N = res(c).N;
    Mwall = -sum((y - 0.5) .* RL(1:2:end));
    Mapp  = N*P.Lc*sum(P.Fnodes(:,2)) - sum((y - 0.5) .* P.Fnodes(:,1));
    fprintf('    %2d   %10.5f  %10.5f   %10.5f    %10.5f\n', N, sum(RL(1:2:end)), sum(RL(2:2:end)), Mwall, Mapp);
end
fprintf('    (sum of reactions = - applied forces, wall moment + applied moment = 0)\n\n');

%% 3L - AXIAL STIFFNESS vs N: pure pull of 0.5 N, cells in series
Fpull = zeros(6,1);   Fpull([1 3 5]) = 0.5*[0.25 0.5 0.25];
fprintf('3L     N    k = F / U1 [N/mm]    k x N\n');
kN = zeros(1, 8);
for N = 1:8
    KN = recursiveMatrix(Kc, N);   up = KN(r,r) \ Fpull;
    kN(N) = 0.5 / mean(up([1 3 5]));
    fprintf('    %3d      %10.4f        %8.3f\n', N, kN(N), kN(N)*N);
end
fprintf('    k x N is constant: k = %.2f / N, like N springs in series\n\n', kN(1));

%% 3M - NUMBER OF MERGES: doubling vs one cell at a time
fprintf('3M       N   merges (doubling)   merges (one by one)   system solved\n');
for N = [2 4 8 16 64 256 1024]
    [~, nMerge] = recursiveMatrix(Kc, N);
    fprintf('    %5d        %4d                %5d               6 x 6\n', N, nMerge, N - 1);
end

%% 3N - FIGURES
figure('Name', 'Step 3 - recursive method vs Abaqus', 'Position', [100 100 1100 420]);
subplot(1,2,1);
Nplot = 1:8;   u = zeros(2, numel(Nplot));
for kk = Nplot
    KN = recursiveMatrix(Kc, kk);   uu = KN(r,r) \ P.FR;   u(:,kk) = uu(1:2);
end
semilogy(Nplot, u(1,:), '-o', Nplot, u(2,:), '-s', 'LineWidth', 1.5); hold on;
for c = 1:numel(res)
    semilogy(res(c).N, res(c).uRA(1), 'kp', res(c).N, res(c).uRA(2), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
end
grid on; xlabel('number of cells N'); ylabel('loaded corner displacement [mm]');
legend('U1 recursive', 'U2 recursive', 'Abaqus full model', 'Location', 'northwest');
title('Loaded corner: recursive (lines) vs Abaqus (stars)');
subplot(1,2,2);
uE = cell2mat(cellfun(@(v) v(1:2), ue, 'UniformOutput', false));
uAb = zeros(2, numel(xs));
for m = 1:numel(xs), nE = edgeNodes(S4.XY, xs(m)); uAb(:,m) = UA4(nE(1),:)'; end
plot(xs, uE(1,:), '-o', xs, uE(2,:), '-s', 'LineWidth', 1.5); hold on;
plot(xs, uAb(1,:), 'kp', xs, uAb(2,:), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
grid on; xlabel('x [mm] (cell edges)'); ylabel('displacement of the bottom edge node [mm]');
legend('U1 recursive', 'U2 recursive', 'Abaqus', 'Location', 'northwest');
title('N = 4: all cell edges recovered vs Abaqus');


%% =========================================================================
%                              LOCAL FUNCTIONS
%  =========================================================================
function P = projectData()
%PROJECTDATA  All input data of the project in one place (units: mm, N, MPa)
%  Geometry of one cell (inverted U with two feet)
P.w  = 1;               % beam width [mm]
P.g  = 2;               % gap between the two vertical beams [mm]
P.H  = 10;              % cell height [mm]
P.Lc = 2*P.w + 2*P.g;   % cell length = 6 mm
P.h  = 0.5;             % element size [mm] (square 4-node elements)
%  Material: steel, 2D plane stress
P.E  = 200000;          % Young's modulus [MPa]
P.nu = 0.3;             % Poisson's ratio
P.t  = 1;               % thickness [mm]
P.D  = P.E/(1 - P.nu^2) * [1 P.nu 0; P.nu 1 0; 0 0 (1-P.nu)/2];   % sigma = D * epsilon
%  Load: 3 nodal forces on the right edge (bottom, middle, top node)
%              Fx [N]  Fy [N]
P.Fnodes = [ 0.175   0.05 ;
             0.250   0.10 ;
             0.075   0.05 ];
P.FR = reshape(P.Fnodes', [], 1);      % [Fx1 Fy1 Fx2 Fy2 Fx3 Fy3]'
%  Support: every node of the left edge (x = 0) is fixed (U1 = U2 = 0)
end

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

function nodes = edgeNodes(XY, x0)
%EDGENODES  Nodes on the vertical line x = x0, sorted from bottom to top
nodes = find(abs(XY(:,1) - x0) < 1e-9);
[~, o] = sort(XY(nodes,2));
nodes = nodes(o);
end

function d = nodeDofs(nodes)
%NODEDOFS  DOF numbers of a list of nodes: node n -> 2n-1 (x) and 2n (y)
d = reshape([2*nodes(:)' - 1; 2*nodes(:)'], [], 1);
end

function ke = elemStiff(xy, D, t)
%ELEMSTIFF  8 x 8 stiffness matrix of a CPS4I element (same element as Abaqus)
%  ke = integral( B' D B t dA ), 2 x 2 Gauss points (weights = 1)
%  Shape functions  Ni = 1/4 (1 + xi*xi_i)(1 + eta*eta_i)
%  CPS4I adds 4 internal "bubble" modes (1-xi^2), (1-eta^2), removed at the end:
%  ke = Kuu - Kua * Kaa^-1 * Kau
xin = [-1 1 1 -1];   etn = [-1 -1 1 1];   gp = [-1 1]/sqrt(3);
Kuu = zeros(8);   Kua = zeros(8,4);   Kaa = zeros(4);
for xi = gp
    for eta = gp
        dN  = 0.25 * [xin.*(1 + eta*etn); etn.*(1 + xi*xin)];   % dN/dxi ; dN/deta
        J   = dN * xy;                                          % Jacobian (2 x 2)
        dNx = J \ dN;                                           % dN/dx ; dN/dy
        B = zeros(3,8);                                         % strain = B * d
        B(1,1:2:end) = dNx(1,:);   B(2,2:2:end) = dNx(2,:);
        B(3,1:2:end) = dNx(2,:);   B(3,2:2:end) = dNx(1,:);
        dPx = J \ [-2*xi 0; 0 -2*eta];                          % derivatives of the bubble modes
        G = zeros(3,4);
        G(1,1:2) = dPx(1,:);   G(2,3:4) = dPx(2,:);
        G(3,1:2) = dPx(2,:);   G(3,3:4) = dPx(1,:);
        wt = det(J) * t;
        Kuu = Kuu + B'*D*B*wt;   Kua = Kua + B'*D*G*wt;   Kaa = Kaa + G'*D*G*wt;
    end
end
ke = Kuu - Kua * (Kaa \ Kua');
end

function K = assembleK(XY, EL, D, t)
%ASSEMBLEK  Global stiffness matrix: every element matrix added at its 8 DOFs
nDof = 2*size(XY, 1);
K = sparse(nDof, nDof);
for e = 1:size(EL, 1)
    nodes = EL(e, :);                                   % 4 node numbers
    edof  = reshape([2*nodes-1; 2*nodes], 1, 8);        % their 8 DOFs
    K(edof, edof) = K(edof, edof) + elemStiff(XY(nodes,:), D, t);
end
end

function [K, XY, EL, bDof, iDof] = cellMatrix(P)
%CELLMATRIX  Stiffness matrix of ONE cell (294 x 294) and its DOF groups
%  bDof = the 12 edge DOFs: [left edge bottom->top (x,y) ; right edge bottom->top (x,y)]
%  iDof = the 282 interior DOFs
[XY, EL] = makeMesh(1, P);
K    = full(assembleK(XY, EL, P.D, P.t));
bDof = [nodeDofs(edgeNodes(XY, 0)); nodeDofs(edgeNodes(XY, P.Lc))];
iDof = setdiff((1:size(K,1))', bDof);
end

function Kc = condense(K, keep)
%CONDENSE  Static condensation: keep the DOFs 'keep', eliminate all the others
%  (valid when no external load acts on the eliminated DOFs)
%  Kc = K_BB - K_BI * K_II^-1 * K_IB
drop = setdiff((1:size(K,1))', keep(:));
Kc = K(keep,keep) - K(keep,drop) * (K(drop,drop) \ K(drop,keep));
Kc = full((Kc + Kc')/2);                % remove round-off asymmetry
end

function Dm = mergeBlocks(A, B)
%MERGEBLOCKS  Combine block A (left) with block B (right).
%  A, B: 12 x 12 = [left edge (DOFs 1-6) | right edge (DOFs 7-12)]
%  A's right edge and B's left edge are the same, unloaded interface: it is condensed out.
l = 1:6;   r = 7:12;
M   = A(r,r) + B(l,l);                      % stiffness of the interface (both blocks)
DLL = A(l,l) - A(l,r) * (M \ A(r,l));
DLR =        - A(l,r) * (M \ B(l,r));
DRR = B(r,r) - B(r,l) * (M \ B(l,r));
Dm  = [DLL DLR; DLR' DRR];
Dm  = (Dm + Dm')/2;
end

function uI = recoverInterface(A, B, uL, uR)
%RECOVERINTERFACE  Displacements of the eliminated interface between block A and block B
%  Middle row of the 18 x 18 system:  A_RL U_L + (A_RR + B_LL) U_I + B_LR U_R = 0
%  ->  U_I = -M^-1 (A_RL U_L + B_LR U_R),   M = A_RR + B_LL
l = 1:6;   r = 7:12;
M  = A(r,r) + B(l,l);
uI = -M \ (A(r,l)*uL + B(l,r)*uR);
end

function [KN, nMerge] = recursiveMatrix(Kc, N)
%RECURSIVEMATRIX  12 x 12 matrix of N cells by doubling: 1 -> 2 -> 4 -> 8 ...
%  Blocks of 1, 2, 4 ... cells (P = merge(P, P)) are combined according to the
%  binary digits of N (example: 6 = 4 + 2). N = 2^p needs only p merges.
KN = [];   P = Kc;   nMerge = 0;
while N > 0
    if mod(N, 2) == 1
        if isempty(KN), KN = P; else, KN = mergeBlocks(KN, P); nMerge = nMerge + 1; end
    end
    N = floor(N/2);
    if N > 0, P = mergeBlocks(P, P); nMerge = nMerge + 1; end
end
end

function S = fullFEM(N, P)
%FULLFEM  Conventional FE model of the whole spring (all nodes), K U = F
[XY, EL] = makeMesh(N, P);
K = assembleK(XY, EL, P.D, P.t);
nDof = size(K, 1);
Ln = edgeNodes(XY, 0);   Rn = edgeNodes(XY, N*P.Lc);
F = zeros(nDof, 1);   F(nodeDofs(Rn)) = P.FR;
free = setdiff((1:nDof)', nodeDofs(Ln));
U = zeros(nDof, 1);   U(free) = K(free,free) \ F(free);
R = K*U - F;
S.XY = XY;  S.EL = EL;  S.U = U;  S.R = R;  S.nNode = size(XY,1);
S.uR = U(nodeDofs(Rn));          % right-edge displacements [x y] bottom -> top
S.RL = R(nodeDofs(Ln));          % left-edge reactions      [x y] bottom -> top
end

function r = relDiff(a, b)
%RELDIFF  Largest difference between a and b, relative to the largest value of b
r = max(abs(a(:) - b(:))) / max(abs(b(:)));
end

function s = passFail(value, tol)
%PASSFAIL  'PASS' if value < tol, otherwise 'FAIL'
if value < tol, s = 'PASS'; else, s = 'FAIL'; end
end

function [uR, RL] = abaqusEdges(inpFile, rptFile, N, P)
%ABAQUSEDGES  Abaqus results on the two outer edges of an N-cell spring
%  uR = right-edge displacements [U1 U2] bottom -> top (6 x 1)
%  RL = left-edge reactions      [RF1 RF2] bottom -> top (6 x 1)
[XY, ~] = makeMesh(N, P);
[UA, RA] = abaqusNodal(inpFile, rptFile, XY);
Rn = edgeNodes(XY, N*P.Lc);   Ln = edgeNodes(XY, 0);
uR = reshape(UA(Rn,:)', [], 1);
RL = reshape(RA(Ln,:)', [], 1);
end

function [UA, RA] = abaqusNodal(inpFile, rptFile, XY)
%ABAQUSNODAL  Abaqus displacements and reactions at every MATLAB node
%  UA(n,:) = [U1 U2],  RA(n,:) = [RF1 RF2] of the Abaqus node at the position of MATLAB node n
[lblA, XYA] = readInpNodes(inpFile);
lab = matchNodes(XY, lblA, XYA);
abq = readAbaqusRpt(rptFile, max(lblA));
RA  = abq(lab, 1:2);
UA  = abq(lab, 3:4);
end

function [lbl, XYA] = readInpNodes(fileName)
%READINPNODES  Node labels and coordinates from an Abaqus input file
%  (if the file has several *Node blocks, the largest one is used)
fileName = abqFile(fileName);
lines = strtrim(splitlines(fileread(fileName)));
isKey = startsWith(lines, '*') & ~startsWith(lines, '**');
starts = find(strcmpi(lines, '*Node'));
lbl = [];  XYA = [];
for iN = starts'
    iNend = iN + find(isKey(iN+1:end), 1) - 1;
    nd = str2double(split(lines(iN+1:iNend), ','));
    if size(nd, 1) > numel(lbl)
        lbl = nd(:,1);  XYA = nd(:,2:3);
    end
end
end

function abq = readAbaqusRpt(fileName, nNode)
%READABAQUSRPT  Abaqus report (Unique Nodal: RF1 RF2 U1 U2) -> abq(label,:) = [RF1 RF2 U1 U2]
fileName = abqFile(fileName);
abq = nan(nNode, 4);
rl  = splitlines(fileread(fileName));
hdr = find(contains(rl, 'U.U1'), 1, 'last');          % last table in the file
hdrTok = strsplit(strtrim(rl{hdr}));
hdrTok(strcmp(hdrTok, 'Label')) = [];                 % 'Node Label' is one column
want = {'RF.RF1', 'RF.RF2', 'U.U1', 'U.U2'};
col = zeros(1,4);
for k = 1:4
    j = find(strcmp(hdrTok, want{k}), 1);
    if isempty(j), error('Column %s not found in %s', want{k}, fileName); end
    col(k) = j;
end
for i = hdr+1:numel(rl)
    tok = strsplit(strtrim(rl{i}));
    if numel(tok) ~= numel(hdrTok), continue; end
    v = str2double(tok);
    if any(isnan(v)), continue; end
    n = v(1);
    if n >= 1 && n <= nNode && n == round(n), abq(n,:) = v(col); end
end
end

function lab = matchNodes(XY, lblA, XYA)
%MATCHNODES  Abaqus label of the node at the same position as each MATLAB node
%  (Abaqus and MATLAB number the nodes differently, so we match by coordinates)
[found, loc] = ismember(round(XY*1e6), round(XYA*1e6), 'rows');
if ~all(found), error('Some MATLAB nodes have no Abaqus node at the same position.'); end
lab = lblA(loc);
end

function f = abqFile(name)
%ABQFILE  Finds an Abaqus file: abaqus_files next to this script, next to this script, or the current folder
here = fileparts(mfilename('fullpath'));
cands = {fullfile(here, 'abaqus_files', name), fullfile(here, name), fullfile('abaqus_files', name), name};
for k = 1:numel(cands)
    if isfile(cands{k}), f = cands{k}; return; end
end
error('Abaqus file not found: %s', name);
end

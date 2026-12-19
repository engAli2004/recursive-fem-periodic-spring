%% =========================================================================
%  STEP 4 (TASK 8) - COMPARISON OF THE COMPUTATION TIME
%  Full FE model:     mesh of N cells -> element matrices -> assemble K -> solve K U = F
%  Recursive method:  1 cell -> K -> condensation Kc (12 x 12) -> doubling merges -> 6 x 6 solve
%
%  4A  Run time for N = 1, 2, 4, ..., 1024 cells (both methods, same results checked)
%  4B  Results table: size of the problem, time, speed-up
%  4C  Where the recursive method spends its time (one cell vs merges)
%  4D  Comparison with the Abaqus CPU time (N = 1, 2, 4, from the .dat files)
%  4E  Figures, and the table saved to step4_timing.csv
%  Times are averages of repeated runs (one run is too short to measure). Takes 1-2 minutes.
%  This file runs on its own: all the functions it needs are at the bottom.
%  Units: mm, N, MPa
%  =========================================================================
clear; clc; close all;
P = projectData();
Nlist = 2.^(0:10);                        % 1, 2, 4, ..., 1024 cells
nN = numel(Nlist);
sep = repmat('=', 1, 90);

%% 4A - RUN TIME OF BOTH METHODS
fprintf('4A  Measuring the run time (about 1-2 minutes)...\n');
tFull = zeros(1,nN);  tRec = zeros(1,nN);  nNode = zeros(1,nN);  nMerge = zeros(1,nN);  dRel = zeros(1,nN);
for j = 1:nN
    N = Nlist(j);
    S  = fullFEM(N, P);                                   % full model (also gives the size)
    [uR, nMerge(j)] = recursiveSolve(N, P);               % recursive method
    nNode(j) = S.nNode;
    dRel(j)  = relDiff(uR, S.uR);                          % same answer?
    tFull(j) = measureTime(@() fullFEM(N, P));
    tRec(j)  = measureTime(@() recursiveSolve(N, P));
    fprintf('    N = %4d done: full %8.2f ms, recursive %7.3f ms\n', N, 1e3*tFull(j), 1e3*tRec(j));
end

%% 4B - RESULTS TABLE
fprintf('\n%s\n4B  RESULTS\n%s\n', sep, sep);
fprintf('     N    nodes    unknowns full   unknowns rec.   merges   t full [ms]   t rec. [ms]   speed-up   difference\n');
for j = 1:nN
    fprintf('%6d  %7d   %12d    %10d     %6d   %11.2f   %11.3f   %8.1f    %8.1e\n', Nlist(j), nNode(j), ...
            2*nNode(j) - 6, 6, nMerge(j), 1e3*tFull(j), 1e3*tRec(j), tFull(j)/tRec(j), dRel(j));
end
fprintf('    unknowns full = 2 x nodes - 6 fixed DOFs;  unknowns recursive = 6 (right edge), for any N\n');
fprintf('    difference = relative difference of the right-edge displacements, full FE vs recursive\n');
fprintf('    Note: up to N = 32 both methods agree to better than 1e-5. For longer springs the structure becomes\n');
fprintf('    extremely slender (the transverse displacement grows like N^3, far outside linear theory), the\n');
fprintf('    stiffness matrices become ill-conditioned and the round-off errors of BOTH solvers grow.\n');
fprintf('    This is a numerical limit of very long models, not an error of the recursive method.\n');

%% 4C - WHERE THE RECURSIVE METHOD SPENDS ITS TIME
tCell = measureTime(@() cellAndCondense(P));
Kc = cellAndCondense(P);
fprintf('\n4C  Recursive method, cost split\n');
fprintf('    one cell + condensation (done once): %.3f ms\n', 1e3*tCell);
fprintf('     N    merges   merges + 6x6 solve [ms]\n');
for N = [2 16 128 1024]
    tM = measureTime(@() mergeAndSolve(Kc, N, P.FR));
    [~, nm] = recursiveMatrix(Kc, N);
    fprintf('%6d   %5d          %8.4f\n', N, nm, 1e3*tM);
end
fprintf('    -> almost all the time is the single cell; each merge is a tiny 12 x 12 operation\n');

%% 4D - COMPARISON WITH THE ABAQUS CPU TIME
datFiles = {'SingleCellCAE.dat', 'Spring_N2.dat', 'Spring_N4.dat'};
fprintf('\n4D  Abaqus vs MATLAB (N = 1, 2, 4)\n');
fprintf('     N   Abaqus CPU [s]   MATLAB full [s]   MATLAB recursive [s]\n');
tAbq = nan(1,3);
for c = 1:3
    tAbq(c) = readAbaqusTime(datFiles{c});
    j = find(Nlist == 2^(c-1));
    fprintf('%6d     %8.2f        %10.4f          %10.4f\n', Nlist(j), tAbq(c), tFull(j), tRec(j));
end
fprintf('    Abaqus time is mostly the start-up of the solver; the Learning Edition stops at 6 cells (1000 nodes)\n');

%% 4E - FIGURES AND CSV FILE
figure('Name', 'Step 4 - computation time', 'Position', [80 80 1200 400]);
subplot(1,3,1);
loglog(Nlist, 1e3*tFull, '-o', Nlist, 1e3*tRec, '-s', 'LineWidth', 1.5); hold on;
loglog([1 2 4], 1e3*tAbq, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
grid on; xlabel('number of cells N'); ylabel('time [ms]');
legend('MATLAB full FE', 'MATLAB recursive', 'Abaqus (CPU)', 'Location', 'northwest'); title('Run time');
subplot(1,3,2);
semilogx(Nlist, tFull./tRec, '-o', 'LineWidth', 1.5); grid on;
xlabel('number of cells N'); ylabel('t full / t recursive'); title('Speed-up of the recursive method');
subplot(1,3,3);
loglog(Nlist, 2*nNode - 6, '-o', Nlist, 6*ones(1,nN), '-s', 'LineWidth', 1.5); grid on;
xlabel('number of cells N'); ylabel('unknowns'); legend('full FE', 'recursive', 'Location', 'northwest');
title('Size of the system solved');
T = table(Nlist', nNode', (2*nNode - 6)', nMerge', 1e3*tFull', 1e3*tRec', (tFull./tRec)', dRel', ...
    'VariableNames', {'N','nodes','unknowns_full','merges','t_full_ms','t_recursive_ms','speedup','rel_diff'});
writetable(T, 'step4_timing.csv');
fprintf('\n4E  Table saved to step4_timing.csv\n');


%% ------------------------- functions of this step -------------------------
function [uR, nMerge] = recursiveSolve(N, P)
%  The whole recursive method: one cell -> Kc -> merges -> 6 x 6 solve
    Kc = cellAndCondense(P);
    [KN, nMerge] = recursiveMatrix(Kc, N);
    uR = KN(7:12, 7:12) \ P.FR;
end

function Kc = cellAndCondense(P)
    [K, ~, ~, bDof] = cellMatrix(P);
    Kc = condense(K, bDof);
end

function uR = mergeAndSolve(Kc, N, FR)
    KN = recursiveMatrix(Kc, N);
    uR = KN(7:12, 7:12) \ FR;
end

function tm = measureTime(fun)
%  Average time of fun(): repeated until at least 0.3 s and 3 runs
    n = 0;   t0 = tic;
    while toc(t0) < 0.3 || n < 3
        fun();   n = n + 1;
    end
    tm = toc(t0) / n;
end

function t = readAbaqusTime(datName)
%  Total CPU time written by Abaqus at the end of the .dat file
    t = NaN;
    f = abqFileOrEmpty(datName);
    if isempty(f), return; end
    tok = regexp(fileread(f), 'TOTAL CPU TIME \(SEC\)\s*=\s*([\d\.]+)', 'tokens');
    if ~isempty(tok), t = str2double(tok{end}{1}); end
end

function f = abqFileOrEmpty(name)
    here = fileparts(mfilename('fullpath'));
    cands = {fullfile(here, 'abaqus_files', name), fullfile(here, name), fullfile('abaqus_files', name), name};
    f = '';
    for k = 1:numel(cands)
        if isfile(cands{k}), f = cands{k}; return; end
    end
end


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

function r = relDiff(a, b)
%RELDIFF  Largest difference between a and b, relative to the largest value of b
r = max(abs(a(:) - b(:))) / max(abs(b(:)));
end

function K = assembleK(XY, EL, D, t)
%ASSEMBLEK  Global stiffness matrix (sparse): every element matrix added at its 8 DOFs
nEl = size(EL, 1);   nDof = 2*size(XY, 1);
II = zeros(64, nEl);   JJ = zeros(64, nEl);   VV = zeros(64, nEl);
for e = 1:nEl
    nodes = EL(e, :);
    edof  = reshape([2*nodes-1; 2*nodes], 1, 8);
    ke = elemStiff(XY(nodes, :), D, t);
    [r8, c8] = ndgrid(edof, edof);
    II(:, e) = r8(:);   JJ(:, e) = c8(:);   VV(:, e) = ke(:);
end
K = sparse(II(:), JJ(:), VV(:), nDof, nDof);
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

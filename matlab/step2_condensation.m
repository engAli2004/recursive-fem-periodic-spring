%% =========================================================================
%  STEP 2 (TASK 4) - CONDENSATION OF THE CELL TO ITS LEFT AND RIGHT EDGE DOFs
%      [K_BB K_BI] [U_B]   [F_B]
%      [K_IB K_II] [U_I] = [ 0 ]      no load inside the cell
%      U_I = -K_II^-1 K_IB U_B    ->   Kc = K_BB - K_BI K_II^-1 K_IB  (12 x 12)
%  2A  Partition of the DOFs          2B  Condensed matrix Kc
%  2C  Comparison with Abaqus         2D  Check under load (MATLAB and Abaqus)
%  Units: mm, N, MPa
%  This file runs on its own: all the functions it needs are at the bottom.
%  It needs the Abaqus files CellK_STIF1.mtx, CellK.inp and SingleCellCAE.rpt
%  next to it or in a folder abaqus_files next to it (used only to compare).
%  =========================================================================
clear; clc; close all;
P = projectData();

%% 2A - PARTITION: B = 12 edge DOFs, I = interior DOFs
[K, XY, ~, bDof, iDof] = cellMatrix(P);
fprintf('2A  Cell matrix K: %d x %d\n', size(K));
fprintf('    B (edge DOFs): %d   = 3 left + 3 right nodes, x and y\n', numel(bDof));
fprintf('    I (interior) : %d\n', numel(iDof));
fprintf('    Blocks: K_BB %dx%d, K_BI %dx%d, K_IB %dx%d, K_II %dx%d\n\n', ...
        numel(bDof), numel(bDof), numel(bDof), numel(iDof), numel(iDof), numel(bDof), numel(iDof), numel(iDof));

%% 2B - CONDENSATION: Kc = K_BB - K_BI K_II^-1 K_IB
Kc = condense(K, bDof);
ev = eig(Kc);
fprintf('2B  Condensed cell Kc (12 x 12) [N/mm]\n');
fprintf('    order: left edge bottom/middle/top (x,y) | right edge bottom/middle/top (x,y)\n');
disp(round(Kc, 1));
fprintf('    Symmetric, zero eigenvalues (rigid-body modes kept): %d\n\n', sum(abs(ev) < 1e-8*max(abs(ev))));

%% 2C - COMPARISON WITH ABAQUS: the same condensation applied to the Abaqus matrix
KcA = condense(abaqusCellK(XY), bDof);
dKc = relDiff(Kc, KcA);
fprintf('2C  Kc from the MATLAB matrix vs Kc from the Abaqus matrix: %.1e  ->  %s\n\n', dKc, passFail(dKc, 1e-10));

%% 2D - CHECK UNDER LOAD: left edge clamped, 3 nodal forces on the right edge
uR = Kc(7:12, 7:12) \ P.FR;                 % only 6 unknowns: the right-edge displacements
S  = fullFEM(1, P);                         % full cell (294 DOFs), MATLAB
[uRA, ~] = abaqusEdges('CellK.inp', 'SingleCellCAE.rpt', 1, P);   % Abaqus single cell
fprintf('2D  Right-edge displacements [mm]\n');
fprintf('             condensed Kc (6x6)   full cell (294 DOFs)   Abaqus\n');
lab = {'bottom U1', 'bottom U2', 'middle U1', 'middle U2', 'top U1   ', 'top U2   '};
for k = 1:6
    fprintf('    %s   %14.7f     %14.7f     %12.7f\n', lab{k}, uR(k), S.uR(k), uRA(k));
end
d1 = relDiff(uR, S.uR);   d2 = relDiff(uR, uRA);
fprintf('    Condensed vs full cell: %.1e  ->  %s\n', d1, passFail(d1, 1e-8));
fprintf('    Condensed vs Abaqus   : %.1e  ->  %s\n', d2, passFail(d2, 1e-4));

% the interior displacements can be recovered from the edges: U_I = -K_II^-1 K_IB U_B
UB = [zeros(6,1); uR];
UI = -K(iDof,iDof) \ (K(iDof,bDof) * UB);
fprintf('    Interior displacements recovered from the edges vs full cell: %.1e\n', relDiff(UI, S.U(iDof)));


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

function KA = abaqusCellK(XY)
%ABAQUSCELLK  Cell stiffness matrix exported by Abaqus, in the MATLAB DOF order
%  1) read CellK_STIF1.mtx (678 x 678: 294 nodal DOFs + 384 CPS4I internal modes)
%  2) condense out the internal modes (negative node labels) -> 294 x 294
%  3) reorder the rows/columns so that row 2n-1, 2n = MATLAB node n (x, y)
[K, keys] = readAbaqusMtx('CellK_STIF1.mtx');
iNod = find(keys(:,1) > 0);
KN   = condense(K, iNod);                    % internal modes removed
keyN = keys(iNod, :);
[lblA, XYA] = readInpNodes('CellK.inp');
lab  = matchNodes(XY, lblA, XYA);
perm = zeros(2*numel(lab), 1);
for n = 1:numel(lab)
    for d = 1:2
        perm(2*(n-1) + d) = find(keyN(:,1) == lab(n) & keyN(:,2) == d);
    end
end
KA = KN(perm, perm);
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

function [K, keys] = readAbaqusMtx(fileName)
%READABAQUSMTX  Stiffness matrix written by Abaqus (*Matrix Output, format=matrix input)
%  Each line: rowNode, rowDir, colNode, colDir, value  (only one triangle is written)
%  keys(i,:) = [node, direction] of row i of K   (negative node = CPS4I internal mode)
fileName = abqFile(fileName);
fid = fopen(fileName, 'r');
if fid < 0, error('Cannot open %s', fileName); end
C = textscan(fid, '%f %f %f %f %f', 'Delimiter', ',');
fclose(fid);
data = [C{:}];
keys = unique([data(:,1:2); data(:,3:4)], 'rows');
[~, r] = ismember(data(:,1:2), keys, 'rows');
[~, c] = ismember(data(:,3:4), keys, 'rows');
n = size(keys, 1);
K = full(sparse(r, c, data(:,5), n, n));
K = K + K.' - diag(diag(K));            % complete the symmetric matrix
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

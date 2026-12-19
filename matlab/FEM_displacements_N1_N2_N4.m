%% =========================================================================
%  FEM DISPLACEMENTS OF THE SERPENTINE SPRING: 1 CELL, 2 CELLS, 4 CELLS
%
%  Everything is computed from the finite element theory:
%     geometry and mesh  ->  material matrix D  ->  element matrix ke
%     ->  assembly of K  ->  forces F  ->  supports  ->  solve K U = F
%  Abaqus files are only READ to compare (stiffness matrix and displacements);
%  they are never used to compute anything.
%
%  Conventional FEM of the whole spring (all nodes) for N = 1, 2, 4 cells.
%  The recursive method (condensation + merging) is in a separate file:
%  task5_recursive_method_detailed.m
%
%  Units: mm, N, MPa  ->  K in N/mm, U in mm
%  =========================================================================
clear; clc; close all;

%% ------------------------------ INPUT DATA -------------------------------
% Geometry of one cell (inverted U with two feet), see the cell drawing
w  = 1;           % beam width            [mm]
g  = 2;           % gap between the beams [mm]
H  = 10;          % cell height           [mm]
Lc = 2*w + 2*g;   % cell length = 6 mm
h  = 0.5;         % element size          [mm]  (square 4-node elements)

% Material: steel, plane stress
E  = 200000;      % Young's modulus [MPa]
nu = 0.3;         % Poisson's ratio
t  = 1;           % thickness [mm]

% Load on the RIGHT edge of the spring (3 nodes, bottom -> top)
% Total: Fx = 0.5 N, Fy = 0.2 N, moment M = 0.05 N.mm
%            Fx [N]   Fy [N]
Fnodes = [ 0.175    0.05 ;     % node at y = 0
           0.250    0.10 ;     % node at y = 0.5
           0.075    0.05 ];    % node at y = 1
% Support: all nodes of the LEFT edge (x = 0) fixed, U1 = U2 = 0

Ncases = [1 2 4];              % numbers of cells to analyse

%% --------------------- MATERIAL MATRIX (plane stress) --------------------
%  sigma = D * epsilon,  epsilon = [eps_x; eps_y; gamma_xy]
D = E/(1 - nu^2) * [ 1   nu  0 ;
                     nu  1   0 ;
                     0   0   (1-nu)/2 ];

%% ------------------------- ELEMENT STIFFNESS MATRIX ----------------------
%  ke = integral( B' * D * B * t dA ),  2 x 2 Gauss points
%  CPS4I element: 4 nodes + 4 internal "bubble" modes, removed at the end:
%  ke = Kuu - Kua * inv(Kaa) * Kau
xyElem = [0 0; h 0; h h; 0 h];          % one h x h square, nodes anticlockwise
ke = elemStiff(xyElem, D, t);
fprintf('Element stiffness matrix ke (8 x 8) [N/mm]\n');
fprintf('DOF order: node1 x, node1 y, node2 x, node2 y, ... node4 y\n');
disp(round(ke, 1));
fprintf('Symmetric: %d,  zero eigenvalues (rigid body modes): %d\n\n', ...
        norm(ke - ke', 'fro') < 1e-9*norm(ke, 'fro'), sum(abs(eig(ke)) < 1e-6*max(abs(eig(ke)))));

%% =========================================================================
%  STIFFNESS MATRIX OF ONE CELL: MATLAB vs ABAQUS (before any displacement)
%  Abaqus file CellK_STIF1.mtx, written by the *Matrix Generate step:
%    678 DOFs = 294 nodal DOFs (147 nodes x 2) + 384 internal CPS4I modes
%    (negative node labels). The internal modes are removed exactly as inside
%    our element (K = Kuu - Kua * Kaa^-1 * Kau); then the Abaqus nodes are
%    matched to the MATLAB nodes by their coordinates (different numbering).
%  =========================================================================
% --- MATLAB: assemble K of one cell from the element matrices ---
[XYc, ELc] = makeMesh(1, w, g, H, Lc, h);
Kcell = zeros(2*size(XYc,1));
for e = 1:size(ELc,1)
    nodes = ELc(e,:);   edof = reshape([2*nodes-1; 2*nodes], 1, 8);
    Kcell(edof,edof) = Kcell(edof,edof) + elemStiff(XYc(nodes,:), D, t);
end

% --- Abaqus: read the matrix, remove the internal modes, reorder the nodes ---
mtxFile = findFile('CellK_STIF1.mtx');   inpFile = findFile('CellK.inp');
fprintf('Abaqus files used:\n   %s\n   %s\n', mtxFile, inpFile);
[KA, keysA] = readAbaqusMtx(mtxFile);                       % keysA(i,:) = [node, direction]
iN = find(keysA(:,1) > 0);   iI = find(keysA(:,1) < 0);    % nodal DOFs / internal modes
KAn   = KA(iN,iN) - KA(iN,iI) * (KA(iI,iI) \ KA(iI,iN));   % 294 x 294
keysN = keysA(iN,:);
[lblA, XYA] = readInpNodes(inpFile);
lab  = matchNodes(XYc, lblA, XYA);                          % Abaqus label of each MATLAB node
want = [kron(lab(:), [1; 1])  repmat([1; 2], numel(lab), 1)];   % [node, direction] in MATLAB order
[found, perm] = ismember(want, keysN, 'rows');                  % position of each one in the Abaqus matrix
if ~all(found)
    error(['%d of the %d nodes of CellK.inp are not in CellK_STIF1.mtx (Abaqus node labels %d to %d in the .mtx).\n' ...
           'The two files must come from the SAME Abaqus model and mesh.'], ...
           sum(~found(1:2:end)), numel(lab), min(keysN(:,1)), max(keysN(:,1)));
end
Kabq = KAn(perm, perm);                                     % Abaqus K in the MATLAB DOF order

% --- Comparison ---
fprintf('=====================================================================\n');
fprintf(' STIFFNESS MATRIX OF ONE CELL: MATLAB vs ABAQUS\n');
fprintf('=====================================================================\n');
fprintf('Abaqus matrix read: %d x %d (%d nodal DOFs + %d internal CPS4I modes)\n', ...
        size(KA,1), size(KA,2), numel(iN), numel(iI));
fprintf('After removing the internal modes: %d x %d   MATLAB matrix: %d x %d\n', size(Kabq), size(Kcell));
fprintf('\nFirst 4 x 4 block [N/mm]  (MATLAB nodes 1 and 2 = Abaqus nodes %d and %d)\n', lab(1), lab(2));
fprintf('MATLAB:\n');   disp(round(Kcell(1:4,1:4), 2));
fprintf('Abaqus:\n');   disp(round(Kabq(1:4,1:4), 2));
dK = max(abs(Kcell(:) - Kabq(:))) / max(abs(Kcell(:)));
fprintf('Largest relative difference over the whole matrix: %.1e\n', dK);
if dK < 1e-10
    fprintf('RESULT: PASS - the stiffness matrices of MATLAB and Abaqus are identical\n\n');
else
    fprintf('RESULT: FAIL - the stiffness matrices are different\n\n');
end

%% =========================================================================
%  CONVENTIONAL FEM OF THE WHOLE SPRING
%  =========================================================================
results = struct([]);
figure('Name', 'Deformed shapes (MATLAB FEM)', 'Position', [100 100 900 800]);

for c = 1:numel(Ncases)
    N = Ncases(c);
    fprintf('=====================================================================\n');
    fprintf(' FULL FEM, N = %d cell(s)\n', N);
    fprintf('=====================================================================\n');

    % ---- STEP 1: mesh (node coordinates XY, element connectivity EL) -----
    [XY, EL] = makeMesh(N, w, g, H, Lc, h);
    nNode = size(XY, 1);   nEl = size(EL, 1);   nDof = 2*nNode;
    fprintf('Mesh: %d nodes, %d elements, %d DOFs\n', nNode, nEl, nDof);

    % ---- STEP 2: assembly of the global stiffness matrix K ---------------
    %  node n  ->  DOF 2n-1 (x) and DOF 2n (y)
    K = zeros(nDof);
    for e = 1:nEl
        nodes = EL(e, :);                                  % 4 node numbers
        edof  = reshape([2*nodes-1; 2*nodes], 1, 8);       % their 8 DOFs
        kel   = elemStiff(XY(nodes, :), D, t);             % element matrix
        K(edof, edof) = K(edof, edof) + kel;               % add into K
    end

    % ---- STEP 3: force vector F ------------------------------------------
    leftNodes  = edgeNodes(XY, 0);          % x = 0,      bottom -> top
    rightNodes = edgeNodes(XY, N*Lc);       % x = N * 6,  bottom -> top
    F = zeros(nDof, 1);
    F(2*rightNodes - 1) = Fnodes(:, 1);     % Fx
    F(2*rightNodes)     = Fnodes(:, 2);     % Fy

    % ---- STEP 4: supports (U = 0 on the left edge) -----------------------
    fixedDof = reshape([2*leftNodes'-1; 2*leftNodes'], [], 1);
    freeDof  = setdiff((1:nDof)', fixedDof);

    % ---- STEP 5: solve K U = F on the free DOFs --------------------------
    U = zeros(nDof, 1);
    U(freeDof) = K(freeDof, freeDof) \ F(freeDof);

    % ---- STEP 6: reactions R = K U - F at the support --------------------
    R  = K*U - F;
    U1 = U(1:2:end);   U2 = U(2:2:end);   Umag = sqrt(U1.^2 + U2.^2);

    % ---- Print the results -----------------------------------------------
    fprintf('\nDisplacements of the loaded (right) edge:\n');
    fprintf('     x [mm]   y [mm]      U1 [mm]        U2 [mm]       |U| [mm]\n');
    for n = rightNodes'
        fprintf('   %6.2f   %6.2f   %12.6e   %12.6e   %12.6e\n', XY(n,1), XY(n,2), U1(n), U2(n), Umag(n));
    end
    [Umax, nMax] = max(Umag);
    fprintf('Maximum |U| = %.6e mm at node (x = %.2f, y = %.2f)\n', Umax, XY(nMax,1), XY(nMax,2));

    fprintf('\nReactions at the fixed (left) edge:\n');
    fprintf('     x [mm]   y [mm]      RF1 [N]        RF2 [N]\n');
    for n = leftNodes'
        fprintf('   %6.2f   %6.2f   %12.6e   %12.6e\n', XY(n,1), XY(n,2), R(2*n-1), R(2*n));
    end
    RF1 = sum(R(2*leftNodes-1));   RF2 = sum(R(2*leftNodes));
    fprintf('Total RF1 = %.6f N (applied Fx = %.3f N)\n', RF1, sum(Fnodes(:,1)));
    fprintf('Total RF2 = %.6f N (applied Fy = %.3f N)\n\n', RF2, sum(Fnodes(:,2)));

    % ---- Store -----------------------------------------------------------
    results(c).N = N;          results(c).nNode = nNode;   results(c).nEl = nEl;
    results(c).U1c = U1(rightNodes(1));   results(c).U2c = U2(rightNodes(1));
    results(c).Umax = Umax;

    % ---- Plot the deformed shape coloured by |U| -------------------------
    subplot(numel(Ncases), 1, c);
    sc = 0.15*Lc / Umax;                                    % visual scale factor
    patch('Faces', EL, 'Vertices', XY, 'FaceColor', 'none', 'EdgeColor', [0.8 0.8 0.8]); hold on;
    patch('Faces', EL, 'Vertices', XY + sc*[U1 U2], 'FaceVertexCData', Umag, ...
          'FaceColor', 'interp', 'EdgeColor', [0.3 0.3 0.3]);
    axis equal; axis off; colormap(jet); cb = colorbar; cb.Label.String = '|U| [mm]';
    title(sprintf('N = %d: %d nodes, max |U| = %.4f mm  (deformation x %.0f)', N, nNode, Umax, sc));
end

%% =========================================================================
%  SUMMARY TABLE
%  =========================================================================
fprintf('\n=================================== SUMMARY ===================================\n');
fprintf('  N   nodes  elements   U1 corner [mm]   U2 corner [mm]   max |U| [mm]\n');
for c = 1:numel(results)
    r = results(c);
    fprintf('%3d   %5d   %6d    %13.6e    %13.6e   %11.4e\n', ...
            r.N, r.nNode, r.nEl, r.U1c, r.U2c, r.Umax);
end
fprintf('(corner = bottom node of the loaded right edge, at x = 6N, y = 0)\n');

%% =========================================================================
%  OPTIONAL - side-by-side table with the Abaqus values
%  These numbers were typed from the Abaqus reports. They are ONLY printed
%  next to the MATLAB results; they are NOT used in any calculation above.
%  Set showAbaqus = false to hide this table.
%  =========================================================================
showAbaqus = true;
if showAbaqus
    %         N   U1 corner    U2 corner    max |U|
    abq = [   1   0.0255982    0.0122925    0.0284  ;
              2   0.0592037    0.0622137    0.08588 ;
              4   0.150437     0.351814     0.3826  ];
    fprintf('\n=========================== MATLAB vs ABAQUS (corner node) ===========================\n');
    fprintf('  N    U1 MATLAB     U1 Abaqus     U2 MATLAB     U2 Abaqus    max|U| MATLAB  max|U| Abaqus\n');
    for c = 1:numel(results)
        r = results(c);   a = abq(abq(:,1) == r.N, :);
        fprintf('%3d   %10.6f    %10.6f    %10.6f    %10.6f    %10.5f     %10.5f\n', ...
                r.N, r.U1c, a(2), r.U2c, a(3), r.Umax, a(4));
    end
end


%% =========================================================================
%                              LOCAL FUNCTIONS
%  =========================================================================
function [XY, EL] = makeMesh(N, w, g, H, Lc, h)
%  Structured mesh of N cells: a grid of h x h squares; a square is kept if
%  its centre lies inside the material (left foot, left beam, bridge,
%  right beam, right foot of every cell).
%  XY(n,:) = [x y] of node n,  EL(e,:) = 4 nodes of element e (anticlockwise)
    reg = [0          g/2          0    w;      % left foot   [x1 x2 y1 y2]
           g/2        g/2+w        0    H;      % left beam
           g/2+w      g/2+w+g      H-w  H;      % bridge
           g/2+w+g    g/2+2*w+g    0    H;      % right beam
           g/2+2*w+g  Lc           0    w];     % right foot
    nx = round(N*Lc/h);   ny = round(H/h);
    [I, J] = ndgrid(0:nx-1, 0:ny-1);
    xc = (I(:) + 0.5)*h;   yc = (J(:) + 0.5)*h;   xl = mod(xc, Lc);   % position inside its cell
    keep = false(size(xc));
    for k = 1:size(reg, 1)
        keep = keep | (xl > reg(k,1) & xl < reg(k,2) & yc > reg(k,3) & yc < reg(k,4));
    end
    i = I(keep);   j = J(keep);
    gid = @(a, b) a*(ny+1) + b + 1;                       % grid point number
    corners = [gid(i,j) gid(i+1,j) gid(i+1,j+1) gid(i,j+1)];
    [used, ~, newId] = unique(corners(:));                % keep only used points
    EL = reshape(newId, [], 4);
    gi = floor((used-1)/(ny+1));   gj = mod(used-1, ny+1);
    XY = [gi*h gj*h];
end

function nodes = edgeNodes(XY, x0)
%  Nodes on the vertical line x = x0, sorted from bottom to top
    nodes = find(abs(XY(:,1) - x0) < 1e-9);
    [~, o] = sort(XY(nodes,2));
    nodes = nodes(o);
end

function ke = elemStiff(xy, D, t)
%  CPS4I element stiffness matrix (8 x 8)
%  xy: 4 x 2 node coordinates (anticlockwise)
%  Shape functions  Ni = 1/4 (1 + xi*xi_i)(1 + eta*eta_i)
%  Bubble modes     P1 = 1 - xi^2,  P2 = 1 - eta^2  (for u and for v)
    xin = [-1 1 1 -1];   etn = [-1 -1 1 1];   gp = [-1 1]/sqrt(3);   % Gauss points
    Kuu = zeros(8);   Kua = zeros(8,4);   Kaa = zeros(4);
    for xi = gp
        for eta = gp
            dN  = 0.25 * [xin.*(1 + eta*etn); etn.*(1 + xi*xin)];   % dN/dxi ; dN/deta
            J   = dN * xy;                                          % Jacobian 2 x 2
            dNx = J \ dN;                                           % dN/dx ; dN/dy
            B = zeros(3,8);                                         % strain = B * u
            B(1,1:2:end) = dNx(1,:);   B(2,2:2:end) = dNx(2,:);
            B(3,1:2:end) = dNx(2,:);   B(3,2:2:end) = dNx(1,:);
            dPx = J \ [-2*xi 0; 0 -2*eta];                          % bubble derivatives
            G = zeros(3,4);
            G(1,1:2) = dPx(1,:);   G(2,3:4) = dPx(2,:);
            G(3,1:2) = dPx(2,:);   G(3,3:4) = dPx(1,:);
            wt = det(J) * t;                                        % Gauss weights = 1
            Kuu = Kuu + B'*D*B*wt;   Kua = Kua + B'*D*G*wt;   Kaa = Kaa + G'*D*G*wt;
        end
    end
    ke = Kuu - Kua * (Kaa \ Kua');        % internal modes condensed out
end

% ------------- functions used ONLY to read Abaqus files (comparison) -------------
function f = findFile(name)
%  Looks for an Abaqus file: first in abaqus_files next to this script, then next to the script, then in the current folder
    here = fileparts(mfilename('fullpath'));
    cands = {fullfile(here, 'abaqus_files', name), fullfile(here, name), fullfile('abaqus_files', name), name};
    for k = 1:numel(cands)
        if isfile(cands{k}), f = cands{k}; return; end
    end
    error('File %s not found (put it next to this script or in the folder abaqus_files)', name);
end

function [K, keys] = readAbaqusMtx(fileName)
%  Abaqus .mtx: rowNode, rowDir, colNode, colDir, value (only one triangle is written)
    fid = fopen(fileName, 'r');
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
%  Node labels and coordinates from the Abaqus input file (largest *Node block)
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

function lab = matchNodes(XY, lblA, XYA)
%  Abaqus label of the node at the same position as each MATLAB node
    [found, loc] = ismember(round(XY*1e6), round(XYA*1e6), 'rows');
    if ~all(found), error('Some MATLAB nodes have no Abaqus node at the same position.'); end
    lab = lblA(loc);
end

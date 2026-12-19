%% =========================================================================
%  STEP 1 (TASKS 2 AND 3) - CELL STIFFNESS MATRIX AND SINGLE-CELL TEST
%  1A  Element matrix ke and cell matrix K from the FE theory (MATLAB)
%  1B  Comparison with the matrix exported by Abaqus (*Matrix Generate)
%  1C  Static load on one cell: K U = F, compared with Abaqus at every node
%  Units: mm, N, MPa
%  =========================================================================
clear; clc; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));
P = projectData();

%% 1A - FE THEORY: element matrix ke and cell matrix K
ke = elemStiff([0 0; P.h 0; P.h P.h; 0 P.h], P.D, P.t);   % one 0.5 x 0.5 element
fprintf('1A  Element matrix ke (8 x 8), first row [N/mm]:\n');
disp(round(ke(1,:), 1));
[K, XY, EL] = cellMatrix(P);                                % assembly of the 96 elements
ev = eig((K + K')/2);
fprintf('    Cell: %d nodes, %d elements  ->  K is %d x %d\n', size(XY,1), size(EL,1), size(K));
fprintf('    Symmetry error: %.1e,  zero eigenvalues (rigid-body modes): %d\n\n', ...
        norm(K - K', 'fro')/norm(K, 'fro'), sum(abs(ev) < 1e-8*max(abs(ev))));

%% 1B - COMPARISON WITH ABAQUS: the stiffness matrix
KA = abaqusCellK(XY);          % Abaqus matrix, internal CPS4I modes removed, MATLAB node order
dK = relDiff(K, KA);
fprintf('1B  Abaqus matrix (CellK_STIF1.mtx, 678 x 678) without the CPS4I internal modes: %d x %d\n', size(KA));
fprintf('    K(1,1):  MATLAB %.4f   Abaqus %.4f  N/mm\n', K(1,1), KA(1,1));
fprintf('    Largest relative difference K_MATLAB vs K_Abaqus: %.1e  ->  %s\n\n', dK, passFail(dK, 1e-10));

%% 1C - SINGLE CELL UNDER LOAD: K U = F, compared with Abaqus
nDof = size(K, 1);
Ln = edgeNodes(XY, 0);   Rn = edgeNodes(XY, P.Lc);
F  = zeros(nDof, 1);   F(nodeDofs(Rn)) = P.FR;             % 3 nodal forces on the right edge
fixed = nodeDofs(Ln);   free = setdiff((1:nDof)', fixed);  % left edge clamped
U  = zeros(nDof, 1);   U(free) = K(free,free) \ F(free);   % solve K_ff U_f = F_f
R  = K*U - F;                                              % reactions
U12 = [U(1:2:end) U(2:2:end)];   R12 = [R(1:2:end) R(2:2:end)];
[UA, RA] = abaqusNodal('CellK.inp', 'SingleCellCAE.rpt', XY);   % Abaqus results, same nodes
fprintf('1C  Single cell: left edge clamped, 3 nodal forces on the right edge\n');
fprintf('    Loaded edge     U1 MATLAB    U1 Abaqus    U2 MATLAB    U2 Abaqus   [mm]\n');
for k = 1:3
    n = Rn(k);
    fprintf('    y = %.1f    %11.7f  %11.7f  %11.7f  %11.7f\n', XY(n,2), U12(n,1), UA(n,1), U12(n,2), UA(n,2));
end
fprintf('    Total reactions  MATLAB: RF1 = %.4f N, RF2 = %.4f N   Abaqus: %.4f N, %.4f N\n', ...
        sum(R12(Ln,1)), sum(R12(Ln,2)), sum(RA(Ln,1)), sum(RA(Ln,2)));
dU = relDiff(U12, UA);   dR = relDiff(R12(Ln,:), RA(Ln,:));
fprintf('    Largest relative difference over all %d nodes: U %.1e, reactions %.1e  ->  %s\n', ...
        size(XY,1), dU, dR, passFail(max(dU, dR), 1e-4));
fprintf('    (Abaqus writes 6 significant digits, so about 1e-6 is a perfect match)\n');

figure('Name', 'Step 1 - single cell: MATLAB vs Abaqus');
plot(UA(:,1), U12(:,1), 'o', UA(:,2), U12(:,2), 's'); hold on;
lim = [min([UA(:); 0]) max(UA(:))];   plot(lim, lim, 'k--');
grid on; axis equal; xlabel('Abaqus displacement [mm]'); ylabel('MATLAB, K U = F [mm]');
legend('U1', 'U2', 'MATLAB = Abaqus', 'Location', 'northwest');
title(sprintf('One cell, all %d nodes', size(XY,1)));

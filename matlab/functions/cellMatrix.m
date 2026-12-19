function [K, XY, EL, bDof, iDof] = cellMatrix(P)
%CELLMATRIX  Stiffness matrix of ONE cell (294 x 294) and its DOF groups
%  bDof = the 12 edge DOFs: [left edge bottom->top (x,y) ; right edge bottom->top (x,y)]
%  iDof = the 282 interior DOFs
[XY, EL] = makeMesh(1, P);
K    = full(assembleK(XY, EL, P.D, P.t));
bDof = [nodeDofs(edgeNodes(XY, 0)); nodeDofs(edgeNodes(XY, P.Lc))];
iDof = setdiff((1:size(K,1))', bDof);
end

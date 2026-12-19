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

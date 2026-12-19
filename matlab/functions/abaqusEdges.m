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

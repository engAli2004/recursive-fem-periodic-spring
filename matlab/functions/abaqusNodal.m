function [UA, RA] = abaqusNodal(inpFile, rptFile, XY)
%ABAQUSNODAL  Abaqus displacements and reactions at every MATLAB node
%  UA(n,:) = [U1 U2],  RA(n,:) = [RF1 RF2] of the Abaqus node at the position of MATLAB node n
[lblA, XYA] = readInpNodes(inpFile);
lab = matchNodes(XY, lblA, XYA);
abq = readAbaqusRpt(rptFile, max(lblA));
RA  = abq(lab, 1:2);
UA  = abq(lab, 3:4);
end

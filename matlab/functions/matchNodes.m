function lab = matchNodes(XY, lblA, XYA)
%MATCHNODES  Abaqus label of the node at the same position as each MATLAB node
%  (Abaqus and MATLAB number the nodes differently, so we match by coordinates)
[found, loc] = ismember(round(XY*1e6), round(XYA*1e6), 'rows');
if ~all(found), error('Some MATLAB nodes have no Abaqus node at the same position.'); end
lab = lblA(loc);
end

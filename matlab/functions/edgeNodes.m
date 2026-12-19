function nodes = edgeNodes(XY, x0)
%EDGENODES  Nodes on the vertical line x = x0, sorted from bottom to top
nodes = find(abs(XY(:,1) - x0) < 1e-9);
[~, o] = sort(XY(nodes,2));
nodes = nodes(o);
end

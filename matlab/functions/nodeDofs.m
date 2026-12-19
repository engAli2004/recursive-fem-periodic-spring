function d = nodeDofs(nodes)
%NODEDOFS  DOF numbers of a list of nodes: node n -> 2n-1 (x) and 2n (y)
d = reshape([2*nodes(:)' - 1; 2*nodes(:)'], [], 1);
end

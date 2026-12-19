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

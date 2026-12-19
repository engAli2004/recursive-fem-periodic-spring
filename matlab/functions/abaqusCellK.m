function KA = abaqusCellK(XY)
%ABAQUSCELLK  Cell stiffness matrix exported by Abaqus, in the MATLAB DOF order
%  1) read CellK_STIF1.mtx (678 x 678: 294 nodal DOFs + 384 CPS4I internal modes)
%  2) condense out the internal modes (negative node labels) -> 294 x 294
%  3) reorder the rows/columns so that row 2n-1, 2n = MATLAB node n (x, y)
[K, keys] = readAbaqusMtx('CellK_STIF1.mtx');
iNod = find(keys(:,1) > 0);
KN   = condense(K, iNod);                    % internal modes removed
keyN = keys(iNod, :);
[lblA, XYA] = readInpNodes('CellK.inp');
lab  = matchNodes(XY, lblA, XYA);
perm = zeros(2*numel(lab), 1);
for n = 1:numel(lab)
    for d = 1:2
        perm(2*(n-1) + d) = find(keyN(:,1) == lab(n) & keyN(:,2) == d);
    end
end
KA = KN(perm, perm);
end

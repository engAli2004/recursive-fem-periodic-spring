function Dm = mergeBlocks(A, B)
%MERGEBLOCKS  Combine block A (left) with block B (right).
%  A, B: 12 x 12 = [left edge (DOFs 1-6) | right edge (DOFs 7-12)]
%  A's right edge and B's left edge are the same, unloaded interface: it is condensed out.
l = 1:6;   r = 7:12;
M   = A(r,r) + B(l,l);                      % stiffness of the interface (both blocks)
DLL = A(l,l) - A(l,r) * (M \ A(r,l));
DLR =        - A(l,r) * (M \ B(l,r));
DRR = B(r,r) - B(r,l) * (M \ B(l,r));
Dm  = [DLL DLR; DLR' DRR];
Dm  = (Dm + Dm')/2;
end

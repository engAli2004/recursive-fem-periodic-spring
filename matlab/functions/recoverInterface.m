function uI = recoverInterface(A, B, uL, uR)
%RECOVERINTERFACE  Displacements of the eliminated interface between block A and block B
%  Middle row of the 18 x 18 system:  A_RL U_L + (A_RR + B_LL) U_I + B_LR U_R = 0
%  ->  U_I = -M^-1 (A_RL U_L + B_LR U_R),   M = A_RR + B_LL
l = 1:6;   r = 7:12;
M  = A(r,r) + B(l,l);
uI = -M \ (A(r,l)*uL + B(l,r)*uR);
end

function ke = elemStiff(xy, D, t)
%ELEMSTIFF  8 x 8 stiffness matrix of a CPS4I element (same element as Abaqus)
%  ke = integral( B' D B t dA ), 2 x 2 Gauss points (weights = 1)
%  Shape functions  Ni = 1/4 (1 + xi*xi_i)(1 + eta*eta_i)
%  CPS4I adds 4 internal "bubble" modes (1-xi^2), (1-eta^2), removed at the end:
%  ke = Kuu - Kua * Kaa^-1 * Kau
xin = [-1 1 1 -1];   etn = [-1 -1 1 1];   gp = [-1 1]/sqrt(3);
Kuu = zeros(8);   Kua = zeros(8,4);   Kaa = zeros(4);
for xi = gp
    for eta = gp
        dN  = 0.25 * [xin.*(1 + eta*etn); etn.*(1 + xi*xin)];   % dN/dxi ; dN/deta
        J   = dN * xy;                                          % Jacobian (2 x 2)
        dNx = J \ dN;                                           % dN/dx ; dN/dy
        B = zeros(3,8);                                         % strain = B * d
        B(1,1:2:end) = dNx(1,:);   B(2,2:2:end) = dNx(2,:);
        B(3,1:2:end) = dNx(2,:);   B(3,2:2:end) = dNx(1,:);
        dPx = J \ [-2*xi 0; 0 -2*eta];                          % derivatives of the bubble modes
        G = zeros(3,4);
        G(1,1:2) = dPx(1,:);   G(2,3:4) = dPx(2,:);
        G(3,1:2) = dPx(2,:);   G(3,3:4) = dPx(1,:);
        wt = det(J) * t;
        Kuu = Kuu + B'*D*B*wt;   Kua = Kua + B'*D*G*wt;   Kaa = Kaa + G'*D*G*wt;
    end
end
ke = Kuu - Kua * (Kaa \ Kua');
end

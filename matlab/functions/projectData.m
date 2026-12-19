function P = projectData()
%PROJECTDATA  All input data of the project in one place (units: mm, N, MPa)
%  Geometry of one cell (inverted U with two feet)
P.w  = 1;               % beam width [mm]
P.g  = 2;               % gap between the two vertical beams [mm]
P.H  = 10;              % cell height [mm]
P.Lc = 2*P.w + 2*P.g;   % cell length = 6 mm
P.h  = 0.5;             % element size [mm] (square 4-node elements)
%  Material: steel, 2D plane stress
P.E  = 200000;          % Young's modulus [MPa]
P.nu = 0.3;             % Poisson's ratio
P.t  = 1;               % thickness [mm]
P.D  = P.E/(1 - P.nu^2) * [1 P.nu 0; P.nu 1 0; 0 0 (1-P.nu)/2];   % sigma = D * epsilon
%  Load: 3 nodal forces on the right edge (bottom, middle, top node)
%              Fx [N]  Fy [N]
P.Fnodes = [ 0.175   0.05 ;
             0.250   0.10 ;
             0.075   0.05 ];
P.FR = reshape(P.Fnodes', [], 1);      % [Fx1 Fy1 Fx2 Fy2 Fx3 Fy3]'
%  Support: every node of the left edge (x = 0) is fixed (U1 = U2 = 0)
end

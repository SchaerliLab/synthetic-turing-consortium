function [Lxx,Uxx,Lyy,Uyy,Aexx,Aeyy] = ADI(Axx,Ayy,D,h,dt)
% Laplace(A) approximation with alternating direction implicit solution
% Axx and Ayy the second derivatives in x and y directions 
% generated with Laplace.m
% concentration matrix size: (nx1+1) x (nx2+1)
% Boundary: struct with the boundary conditions: 'noflux', 'pbc' or 'dirichlet'
% fields: Boundary_up, Boundary_down, Boundary_left, Boundary_right
% Solve diffusion equation:
% impl: L(U*c) = c
% x:expl, y:impl
% c = Lyy\(Aexx*c);
% c = Uyy\c;
% x:impl, y:expl
% c = Lxx\(Aeyy*c);
% c = Uxx\c;

% Laplace ADI
% ADI method for the diffusion
% unit matrix
E = speye(size(Axx));

% implicit matrix:
Aixx = E-D*dt/h^2/2*Axx;
Aiyy = E-D*dt/h^2/2*Ayy;
% LU decomposition:
[Lxx,Uxx] = lu(Aixx);
[Lyy,Uyy] = lu(Aiyy);
clear Aixx Aiyy

% explicit matrix:
Aexx = E+D*dt/h^2/2*Axx;
Aeyy = E+D*dt/h^2/2*Ayy;

end


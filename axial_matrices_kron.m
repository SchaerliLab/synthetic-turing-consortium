function [MppX,MpmX,MmpX,MmmX,MppY,MpmY,MmpY,MmmY] = axial_matrices_kron(nx1,nx2,Boundary,h)
% Axial terms
% nabla(A*(nabla(B))) = 1/(2h^2)[(A(i+1,j)+A(i,j))(B(i+1,j)-B(i,j)) - (A(i-1,j)+A(i,j))(B(i,j)-B(i-1,j)) +
% (A(i,j+1)+A(i,j))(B(i,j+1)-B(i,j)) - (A(i,j-1)+A(i,j))(B(i,j)-B(i,j-1))] = 
% (MppY*A).*(MmpY*B) - (MpmY*A).*(MmmY*B) + (MppX*A).*(MmpX*B) - (MpmX*A).*(MmmX*B)
% concentration matrix size: (nx1+1) x (nx2+1)
% Boundary: struct with the boundary conditions: 'noflux', 'pbc' or 'dirichlet'
% fields: Boundary_up, Boundary_down, Boundary_left, Boundary_right

% y direction 1D:
% MppY: A(i+1)+A(i)
MppY = spdiags([ones(nx1+1,1) ones(nx1+1,1)],[0 1],nx1+1,nx1+1);
% MpmY: A(i-1)+A(i)
MpmY = spdiags([ones(nx1+1,1) ones(nx1+1,1)],[-1 0],nx1+1,nx1+1);
% MmpY: B(i+1)-B(i)
MmpY = spdiags([-ones(nx1+1,1) ones(nx1+1,1)],[0 1],nx1+1,nx1+1);
% MmmY: B(i)-B(i-1)
MmmY = spdiags([-ones(nx1+1,1) ones(nx1+1,1)],[-1 0],nx1+1,nx1+1);

% x direction 1D:
% MppX: A(i+1)+A(i)
MppX = spdiags([ones(nx2+1,1) ones(nx2+1,1)],[0 1],nx2+1,nx2+1);
% MpmX: A(i-1)+A(i)
MpmX = spdiags([ones(nx2+1,1) ones(nx2+1,1)],[-1 0],nx2+1,nx2+1);
% MmpX: B(i+1)-B(i)
MmpX = spdiags([-ones(nx2+1,1) ones(nx2+1,1)],[0 1],nx2+1,nx2+1);
% MmmX: B(i)-B(i-1)
MmmX = spdiags([-ones(nx2+1,1) ones(nx2+1,1)],[-1 0],nx2+1,nx2+1);

% Boundary conditions on 1D y:
switch Boundary.Boundary_down
    case 'noflux'
        MppY(end,end-1) = 1; % no flux
        MmpY(end,end-1) = 1; % no flux
    case 'pbc'
        MppY(end,1) = 1; % pbc
        MmpY(end,1) = 1; % pbc
    case 'dirichlet'
        MppY(end,:) = 0; % dirichlet
        MmpY(end,:) = 0; % dirichlet
end
switch Boundary.Boundary_up
    case 'noflux'
        MpmY(1,2) = 1; % no flux
        MmmY(1,2) = -1; % no flux
    case 'pbc'
        MpmY(1,end) = 1; % pbc
        MmmY(1,end) = -1; % pbc
    case 'dirichlet'
        MpmY(1,:) = 0; % dirichlet
        MmmY(1,:) = 0; % dirichlet
end


% Boundary conditions on 1D x:
switch Boundary.Boundary_right
    case 'noflux'
        MppX(end,end-1) = 1; % no flux
        MmpX(end,end-1) = 1; % no flux
    case 'pbc'
        MppX(end,1) = 1; % pbc
        MmpX(end,1) = 1; % pbc
    case 'dirichlet'
        MppX(end,:) = 0; % dirichlet
        MmpX(end,:) = 0; % dirichlet
end
switch Boundary.Boundary_left
    case 'noflux'
        MpmX(1,2) = 1; % no flux
        MmmX(1,2) = -1; % no flux
    case 'pbc'
        MpmX(1,end) = 1; % pbc
        MmmX(1,end) = -1; % pbc
    case 'dirichlet'
        MppX(1,:) = 0; % dirichlet
        MmpX(1,:) = 0; % dirichlet
end

% creating the 2D matrices y:
MppY = kron(speye(nx2+1),MppY);
MpmY = kron(speye(nx2+1),MpmY);
MmpY = kron(speye(nx2+1),MmpY);
MmmY = kron(speye(nx2+1),MmmY);
% creating the 2D matrices x:
MppX = kron(MppX,speye(nx1+1));
MpmX = kron(MpmX,speye(nx1+1));
MmpX = kron(MmpX,speye(nx1+1));
MmmX = kron(MmmX,speye(nx1+1));

% apply dirichlet boundary condition if necessary (delete lines)
MppX = dirichlet_BC(Boundary,MppX,nx1);
MpmX = dirichlet_BC(Boundary,MpmX,nx1);
MmpX = dirichlet_BC(Boundary,MmpX,nx1);
MmmX = dirichlet_BC(Boundary,MmmX,nx1);
MppY = dirichlet_BC(Boundary,MppY,nx1);
MpmY = dirichlet_BC(Boundary,MpmY,nx1);
MmpY = dirichlet_BC(Boundary,MmpY,nx1);
MmmY = dirichlet_BC(Boundary,MmmY,nx1);

% put 1/(2h^2) into the first terms:
MppY = MppY/(2*h^2);
MpmY = MpmY/(2*h^2);
MppX = MppX/(2*h^2);
MpmX = MpmX/(2*h^2);

end


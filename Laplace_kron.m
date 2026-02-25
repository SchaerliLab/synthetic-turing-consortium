function [Laplace,Axx,Ayy] = Laplace_kron(nx1,nx2,Boundary,h)
% Laplace(A) approximation, L = 1/h^2*(Axx+Ayy);
% concentration matrix size: (nx1+1) x (nx2+1)
% Boundary: struct with the boundary conditions: 'noflux', 'pbc' or 'dirichlet'
% fields: Boundary_up, Boundary_down, Boundary_left, Boundary_right

% y direction 1D:
Ayy = spdiags([ones(nx1+1,1) -2*ones(nx1+1,1) ones(nx1+1,1)],[-1 0 1],nx1+1,nx1+1);
% x direction 1D:
Axx = spdiags([ones(nx2+1,1) -2*ones(nx2+1,1) ones(nx2+1,1)],[-1 0 1],nx2+1,nx2+1);

% Boundary conditions on 1D:
switch Boundary.Boundary_up
    case 'noflux'
        Ayy(1,2) = 2; % no flux
    case 'pbc'
        Ayy(1,end) = 1; % pbc
    case 'dirichlet'
        Ayy(1,:) = 0;
end
switch Boundary.Boundary_down
    case 'noflux'
        Ayy(end,end-1) = 2; % no flux
    case 'pbc'
        Ayy(end,1) = 1; % pbc
    case 'dirichlet'
        Ayy(end,:) = 0;
end
switch Boundary.Boundary_left
    case 'noflux'
        Axx(1,2) = 2; % no flux
    case 'pbc'
        Axx(1,end) = 1; % pbc
    case 'dirichlet'
        Axx(1,:) = 0;
end
switch Boundary.Boundary_right
    case 'noflux'
        Axx(end,end-1) = 2; % no flux
    case 'pbc'
        Axx(end,1) = 1; % pbc
    case 'dirichlet'
        Axx(end,:) = 0;
end

% creating the 2D matrices
Ayy = kron(speye(nx2+1),Ayy);
Axx = kron(Axx,speye(nx1+1));

% Dirichlet
switch Boundary.Boundary_left
        case 'dirichlet'
        Ayy(1:nx1+1,:) = 0;
end
switch Boundary.Boundary_right
        case 'dirichlet'
        Ayy(end-(nx1+1)+1:end,:) = 0;
end
switch Boundary.Boundary_up
    case 'dirichlet'
        Axx(1:nx1+1:end,:) = 0;
end
switch Boundary.Boundary_down
    case 'dirichlet'
        Axx(nx1+1:nx1+1:end,:) = 0;
end
Laplace = 1/h^2*(Axx+Ayy);

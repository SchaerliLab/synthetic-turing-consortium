function M = dirichlet_BC(Boundary,M,nx1)
% Dirichlet boundary condition for the full matrix
% Boundary: struct with the boundary conditions: 'noflux', 'pbc' or 'dirichlet'
% fields: Boundary_up, Boundary_down, Boundary_left, Boundary_right
% M: the sparse matrix, size: (nx1+1) x (nx2+1)

switch Boundary.Boundary_up
    case 'dirichlet'
        M(1:nx1+1:end,:) = 0;
end
switch Boundary.Boundary_down
    case 'dirichlet'
        M(nx1+1:nx1+1:end,:) = 0;
end
switch Boundary.Boundary_left
    case 'dirichlet'
        M(1:nx1+1,:) = 0;
end
switch Boundary.Boundary_right
    case 'dirichlet'
        M(end-(nx1+1)+1:end,:) = 0;
end
end
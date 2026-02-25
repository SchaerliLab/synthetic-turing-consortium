function [Mpp1,Mnp1,Mpn1,Mnn1,Mpp2,Mnp2,Mpn2,Mnn2] = diagonal_matrices_kron(nx1,nx2,Boundary,h)
% Diagonal terms
% nabla(A*(nabla(B))) = 1/(8h^2)[(A(i+1,j+1)+A(i,j))(B(i+1,j+1)-B(i,j))+
% (A(i-1,j+1)+A(i,j))(B(i-1,j+1)-B(i,j))+(A(i+1,j-1)+A(i,j))(B(i+1,j-1)-B(i,j))+
% (A(i-1,j-1)+A(i,j))(B(i-1,j-1)-B(i,j)) =
% (Mpp1*A).*(Mpp2*B)+(Mpn1*A).*(Mpn2*B)+(Mnp1*A).*(Mnp2*B)+(Mnn1*A).*(Mnn2*B)
% concentration matrix size: (nx1+1) x (nx2+1)
% Boundary: struct with the boundary conditions: 'noflux', 'pbc' or 'dirichlet'
% fields: Boundary_up, Boundary_down, Boundary_left, Boundary_right

% y direction 1D:
Ayp = spdiags(ones(nx1+1,1),1,nx1+1,nx1+1);  % A(i+1,j)
Ayn = spdiags(ones(nx1+1,1),-1,nx1+1,nx1+1); % A(i-1,j)
% x direction 1D:
Axp = spdiags(ones(nx2+1,1),1,nx2+1,nx2+1);  % A(i,j+1)
Axn = spdiags(ones(nx2+1,1),-1,nx2+1,nx2+1); % A(i,j-1)

% Boundary conditions on 1D y:
switch Boundary.Boundary_down
    case 'noflux'
        Ayp(end,end-1) = 1; % no flux
    case 'pbc'
        Ayp(end,1) = 1; % pbc
    case 'dirichlet'
        Ayp(end,:) = 0; % dirichlet
end
switch Boundary.Boundary_up
    case 'noflux'
        Ayn(1,2) = 1; % no flux
    case 'pbc'
        Ayn(1,end) = 1; % pbc
    case 'dirichlet'
        Ayn(1,:) = 0; % dirichlet
end


% Boundary conditions on 1D x:
switch Boundary.Boundary_right
    case 'noflux'
        Axp(end,end-1) = 1; % no flux
    case 'pbc'
        Axp(end,1) = 1; % pbc
    case 'dirichlet'
        Axp(end,:) = 0; % dirichlet
end
switch Boundary.Boundary_left
    case 'noflux'
        Axn(1,2) = 1; % no flux
    case 'pbc'
        Axn(1,end) = 1; % pbc
    case 'dirichlet'
        Axn(1,:) = 0; % dirichlet
end

% creating the 2D matrices:
% Mpp1: A(i+1,j+1)
Mpp1 = kron(Axp,Ayp);
% Mnp1: A(i-1,j+1)
Mnp1 = kron(Axp,Ayn);
% Mpn1: A(i+1,j-1)
Mpn1 =  kron(Axn,Ayp);
% Mnn1: A(i-1,j-1)
Mnn1 =  kron(Axn,Ayn);

% matrix size
nn = (nx1+1)*(nx2+1);

% with negative diagonals
% Mpp2: A(i+1,j+1)-A(i,j)
Mpp2 = Mpp1 - speye(nn,nn);
% Mnp1: A(i-1,j+1)-A(i,j)
Mnp2 = Mnp1 - speye(nn,nn);
% Mpn1: A(i+1,j-1)-A(i,j)
Mpn2 = Mpn1 - speye(nn,nn);
% Mnn1: A(i-1,j-1)-A(i,j)
Mnn2 = Mnn1 - speye(nn,nn);

% ones in the diagonal: 
% Mpp1 = A(i+1,j+1)+A(i,j)
Mpp1 = Mpp1 + speye(nn,nn);
% Mnp1: A(i-1,j+1)+A(i,j)
Mnp1 = Mnp1 + speye(nn,nn);
% Mpn1: A(i+1,j-1)+A(i,j)
Mpn1 = Mpn1 + speye(nn,nn);
% Mnn1: A(i-1,j-1)+A(i,j)
Mnn1 = Mnn1 + speye(nn,nn);

% apply dirichlet boundary condition if necessary (delete lines)
Mpp1 = dirichlet_BC(Boundary,Mpp1,nx1);
Mnp1 = dirichlet_BC(Boundary,Mnp1,nx1);
Mpn1 = dirichlet_BC(Boundary,Mpn1,nx1);
Mnn1 = dirichlet_BC(Boundary,Mnn1,nx1);
Mpp2 = dirichlet_BC(Boundary,Mpp2,nx1);
Mnp2 = dirichlet_BC(Boundary,Mnp2,nx1);
Mpn2 = dirichlet_BC(Boundary,Mpn2,nx1);
Mnn2 = dirichlet_BC(Boundary,Mnn2,nx1);

% put 1/(8h^2) into the first terms:
Mpp1 = Mpp1/(8*h^2);
Mnp1 = Mnp1/(8*h^2);
Mpn1 = Mpn1/(8*h^2);
Mnn1 = Mnn1/(8*h^2);

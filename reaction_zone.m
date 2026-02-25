function R = reaction_zone(nx1,nx2,Boundary)
%reaction_zone: Determine the region where reactions take place 
% (not Dirichlet BC part)


% if we do not have just zeros on the boundary, we should not calculate the
% reaction kinetics terms  there and we need this part

% size of the reaction zone
R = true(nx1+1,nx2+1);

% Dirichlet boundary conditions
switch Boundary.Boundary_up
    case 'dirichlet'
        R(1,:) = false;
end
switch Boundary.Boundary_down
    case 'dirichlet'
        R(nx1+1,:) = false;
end
switch Boundary.Boundary_left
    case 'dirichlet'
        R(:,1) = false;
end
switch Boundary.Boundary_right
    case 'dirichlet'
        R(:,nx2+1) = false;
end

% get a column vector
R = R(:);

end


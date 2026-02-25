function Boundary = select_BC(simtype,straintype)
%select_BC Select boundary conditions for the different simulation zones

switch simtype
    case 'colony'
        % upper bounary: 'noflux', 'pbc' or 'dirichlet'
        Boundary.Boundary_up = 'noflux';
        % down bounary: 'noflux', 'pbc' or 'dirichlet'
        Boundary.Boundary_down = 'noflux';
        % left bounary: 'noflux', 'pbc' or 'dirichlet'
        Boundary.Boundary_left = 'noflux';
        % right bounary: 'noflux', 'pbc' or 'dirichlet'
        Boundary.Boundary_right = 'noflux';
    case 'lawn'
        switch straintype
            case 'WT'
                % upper bounary: 'noflux', 'pbc' or 'dirichlet'
                Boundary.Boundary_up = 'noflux';
                % down bounary: 'noflux', 'pbc' or 'dirichlet'
                Boundary.Boundary_down = 'noflux';
                % left bounary: 'noflux', 'pbc' or 'dirichlet'
                Boundary.Boundary_left = 'noflux';
                % right bounary: 'noflux', 'pbc' or 'dirichlet'
                Boundary.Boundary_right = 'noflux';
            otherwise
                % upper bounary: 'noflux', 'pbc' or 'dirichlet'
                Boundary.Boundary_up = 'pbc';
                % down bounary: 'noflux', 'pbc' or 'dirichlet'
                Boundary.Boundary_down = 'pbc';
                % left bounary: 'noflux', 'pbc' or 'dirichlet'
                Boundary.Boundary_left = 'pbc';
                % right bounary: 'noflux', 'pbc' or 'dirichlet'
                Boundary.Boundary_right = 'pbc';
        end
    case 'skirt'
        % upper bounary: 'noflux', 'pbc' or 'dirichlet'
        Boundary.Boundary_up = 'pbc';
        % down bounary: 'noflux', 'pbc' or 'dirichlet'
        Boundary.Boundary_down = 'pbc';
        % left bounary: 'noflux', 'pbc' or 'dirichlet'
        Boundary.Boundary_left = 'noflux';
        % right bounary: 'noflux', 'pbc' or 'dirichlet'
        Boundary.Boundary_right = 'noflux';
end

end


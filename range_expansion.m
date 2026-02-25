%% auxotrophs growing together
clc
clear
close all

%% Parameters

% simulation type: 'lawn', 'colony', 'colony_small' or 'skirt'
simtype = 'colony';

% strain type: '' (testing), 'WT' (wild type),
% 'Pu' (increased proline uptake), 'Pp' (increased proline production)
straintype = 'Pp';

nt = 1e3;   % time steps
L1 = 1e2*5; % length in "y" direction
T = 1e2;    % simulation time
c0 = 1e-2;  % initial cell concentration inside the coffee ring
% how much more cells we have in the coffee ring
coffee_ratio = 1e2;

% ratio of the axial part in the finite difference method
theta = 2/3;

% initial ratio for A
ratioA = 0.5;

% noise in [0,1] for the initial condition
switch simtype
    case {'skirt','lawn'}
        init_noise_coffee = 1/2; 
    case {'colony', 'colony_small'}
        init_noise_coffee = 1/4; % 1, 1/4, 0
end
% initial noise inside the coffee ring
init_noise = init_noise_coffee*1e-2;

% ratio for the simulation time when the cell diffusion, and proliferation 
% outside of the colony stops (T_stop>=1, it does not stop)
switch simtype
    case {'colony', 'colony_small'}
        T_stop = .7;
    otherwise
        T_stop = 1;
end

% save 10 image for timelapse
timelapse = false;

% save images and their data
save_images = true;
% name extension for saving
nam_ext = '';%'WT';%'chi_-0.01';

% number of plots during the simulation
n_plot = 1e2;

% specific spatial and time scale, resolution settings for the different
% simulation types
switch simtype
    case 'skirt'
        % number of divisions in "y" direction -> n+1 grid points
        nx1 = 100*2;
        % number of divisions in "x" direction -> n+1 grid points
        nx2 = 300;
        % coffee ring width
        width = nx2/100;
        L1 = L1/10*2;
        nt = nt*2;
    case {'colony', 'colony_small'}
        % number of divisions in "y" direction -> n+1 grid points
        nx1 = 400;
        % number of divisions in "x" direction -> n+1 grid points
        nx2 = 400;
        % coffee ring radius
        R_coffee = (nx1/2)*0.35;
        % coffee ring width
        width = nx1/100;
        % L1 = L1/2;
        switch straintype
            case 'WT'
                T = 0.75*T;
        end
    case 'lawn'
        % number of divisions in "y" direction -> n+1 grid points
        nx1 = 200;
        % number of divisions in "x" direction -> n+1 grid points
        nx2 = 200;
        switch straintype
            case 'WT'
%                 T = T/5;
                nt = nt*2;
            otherwise
                % smaller size
                L1 = L1/10;
                T = T*2;
                nt = nt*10;
        end
    otherwise
        error('''simtype'' should be ''lawn'', ''colony'', ''colony_small'' or ''skirt''!')
end

if save_images
    foldername = ['output/' simtype];
    % create output directory
    if ~exist(foldername, 'dir')
        mkdir(foldername);
    end
end

% A: blue, B: yellow, b: proline, a: triptophan
kA = 1; % growth rate
kB = 1; % growth rate

% distinguisability parameter for entropy
kS = 0.01; 

% interaction between A and B (attractive: chi<0)
chiAB = -0.01*0;

% for WT these are not even necessary
kAa = 1; % A -> a
switch straintype
    case 'Pp'
        kBb = 1;
        kAb = .3;
    case 'Pu'
        kBb = .1;
        kAb = 1;
        kS = 0;
    otherwise
        % testing parameters
        kBb = .1;
        kAb = .3;
end
kBa = 1; % a + B -> B

D = 1;      % cell diffusion rate
D2 = 100;   % amino acid diffusion coefficient / D

% numerical safety for molar fraction calculation
epsilon = 1e-10;

% compatitive lotka volterra cross competition parameter
kAB = 1.5; % 1.2
kBA = kAB; % 1.2

% spatial and time steps
h = L1/nx1;
dt = T/nt;
alpha = D*dt/h^2;
alpha2 = D2*dt/h^2;
L2 = h*nx2;

%% Boundary conditions

% select the boundary conditions according to the simulation type
Boundary = select_BC(simtype,straintype);

%% initial condition

A = zeros(nx1+1,nx2+1);
B = zeros(nx1+1,nx2+1);

% set random number generator for reproducibility
rng(1)

switch simtype
    case 'skirt'
        % start from coffee ring
        if ratioA <= .5
            A(:,1:width) = ratioA*coffee_ratio*c0*(1+2*init_noise_coffee*(rand(nx1+1,width)-.5));
            B(:,1:width) = coffee_ratio*c0-A(:,1:width);
        else
            B(:,1:width) = (1-ratioA)*coffee_ratio*c0*(1+2*init_noise_coffee*(rand(nx1+1,width)-.5));
            A(:,1:width) = coffee_ratio*c0-B(:,1:width);
        end

    case 'lawn'
        switch straintype
            case 'WT'
                % start from random seeds
                n_seed = 400;
                % whole area
                A(randi([1,(nx1+1)*(nx2+1)],round(ratioA*n_seed),1)) = c0;
                B(randi([1,(nx1+1)*(nx2+1)],round((1-ratioA)*n_seed),1)) = c0;
                % positions for voronoi diagram calculation
                [row,col]=ind2sub(size(A),find((A(:)+B(:))~=0));
            otherwise
                if ratioA <= .5
                    % start from continuous state with noise symmetrically
                    A = ratioA*c0*(1+2*init_noise*(rand(numel(A),1)-.5));
                    B = c0-A;
                else
                    % start from continuous state with noise symmetrically
                    B = (1-ratioA)*c0*(1+2*init_noise*(rand(numel(B),1)-.5));
                    A = c0-B;
                end
        end

    case 'colony'
        % positions for initial colony 
        [X,Y] = meshgrid(1:nx2+1,1:nx1+1);
        % center the origo to zero
        X = X-(nx2/2+1);
        Y = Y-(nx1/2+1);
        % squared radius
        R2 = X.^2+Y.^2;
        % inner elements
        inner = R2(:)<R_coffee^2;
        % coffee ring
        coffee = inner & R2(:)>(R_coffee-width)^2;

        if ratioA <= .5
            % start from continuous state with noise symmetrically
            A(inner) = ratioA*c0*(1+2*init_noise*(rand(sum(inner==true),1)-.5));
            B(inner) = c0-A(inner);%.005*(.5+.5*rand(nx1+1,nx2/2+1));
            A(coffee) = ratioA*coffee_ratio*c0*(1+2*init_noise_coffee*(rand(sum(coffee==true),1)-.5));
            B(coffee) = coffee_ratio*c0-A(coffee);
        else
            % start from continuous state with noise symmetrically
            B(inner) = (1-ratioA)*c0*(1+2*init_noise*(rand(sum(inner==true),1)-.5));
            A(inner) = c0-B(inner);%.005*(.5+.5*rand(nx1+1,nx2/2+1));
            B(coffee) = (1-ratioA)*coffee_ratio*c0*(1+2*init_noise_coffee*(rand(sum(coffee==true),1)-.5));
            A(coffee) = coffee_ratio*c0-B(coffee);
        end

    case 'colony_small'

        % positions for initial colony 
        [X,Y] = meshgrid(1:nx2+1,1:nx1+1);
        % center the origo to zero
        X = X-(nx2/2+1);
        Y = Y-(nx1/2+1);
        % squared radius
        R2 = X.^2+Y.^2;

        % small colonies
        R_coffee = round(R_coffee/5);

        % inner elements
        inner = R2(:)<R_coffee^2;

        % left bottom
        B(inner & X(:)<0 & Y(:)<=0) = 1;
        % right top
        B(inner & X(:)>0 & Y(:)>0) = 1;
        % left top
        A(inner & X(:)<0 & Y(:)>0) = 1;
        % right bottom
        A(inner & X(:)>0 & Y(:)<0) = 1;

        % little longer simulations
        T = 2*T;
        nt = 2*nt;

end

% for WT we do not need amino acids
% in other cases we start with zero amino acid concentration
switch straintype
    case 'WT'
        a = [];
        b = [];
    otherwise
        a = 0*A;
        b = 0*B;
end

%% Building the necessary matrices

% Nabla(A*Nabla(B)) axial part
[MppX,MpmX,MmpX,MmmX,MppY,MpmY,MmpY,MmmY] = axial_matrices_kron(nx1,nx2,Boundary,h);

if theta < 1
    % Nabla(A*Nabla(B)) diagonal part
    [Mpp1,Mnp1,Mpn1,Mnn1,Mpp2,Mnp2,Mpn2,Mnn2] = diagonal_matrices_kron(nx1,nx2,Boundary,h);
end

% Laplace
[Laplace,Axx,Ayy] = Laplace_kron(nx1,nx2,Boundary,h);

% ADI matrices
[Lxx,Uxx,Lyy,Uyy,Aexx,Aeyy] = ADI(Axx,Ayy,D2,h,dt);

%% Reaction zone for dirichlet boundary conditions

if any(structfun(@(x) isequal(x, 'dirichlet'), Boundary))
    error('We should use reaction zones.')
end
% R = reaction_zone(nx1,nx2,Boundary);

%% Simulation

% name for saving
if ~isempty(nam_ext)
    nam_ext = ['_',nam_ext];
end
savingName = ['output/' simtype '/' simtype '_kAa_' num2str(kAa) '_kBb_' num2str(kBb) '_kAb_' num2str(kAb) '_kBa_' num2str(kBa) '_kAB_' num2str(kAB) '_noise_' num2str(init_noise_coffee) nam_ext];

% vectorization
A = A(:);
B = B(:);
a = a(:);
b = b(:);

% follow the simulation with regular plot
if n_plot > 0
    hf = figure;
    set(hf,'Position',[104         189        1710         872])
    switch straintype
        case 'WT'
            tiledlayout(1,3,'TileSpacing','tight');
            nexttile
            hC = nextsurf(reshape(A+B,[nx1+1,nx2+1]),L1,L2,nx1,nx2,'C');
            nexttile
            hA = nextsurf(reshape(A,[nx1+1,nx2+1]),L1,L2,nx1,nx2,'A');
            nexttile
            hB = nextsurf(reshape(B,[nx1+1,nx2+1]),L1,L2,nx1,nx2,'B');
        otherwise
            tiledlayout(2,3,'TileSpacing','tight');
            nexttile
            hC = nextsurf(reshape(A+B,[nx1+1,nx2+1]),L1,L2,nx1,nx2,'C');
            nexttile
            hA = nextsurf(reshape(A,[nx1+1,nx2+1]),L1,L2,nx1,nx2,'A');
            nexttile
            hB = nextsurf(reshape(B,[nx1+1,nx2+1]),L1,L2,nx1,nx2,'B');
            nexttile
            ha = nextsurf(reshape(a,[nx1+1,nx2+1]),L1,L2,nx1,nx2,'a');
            nexttile
            hb = nextsurf(reshape(b,[nx1+1,nx2+1]),L1,L2,nx1,nx2,'b');
            nexttile
            yellowBlueImage = cat(3, reshape(B,[nx1+1,nx2+1]), reshape(B,[nx1+1,nx2+1]), reshape(A,[nx1+1,nx2+1]));
            him = imagesc(yellowBlueImage);
            axis("equal","tight","off")
    end
    drawnow
end

nn = size(A,1);

if timelapse==true 
    % store yellow ratio
    ratio = zeros(n_plot,1);
    ratio(1) = sum(B,"all")/(sum(B,"all")+sum(A,"all"));
    if save_images==true
        save([savingName '_timelapse_T_0.mat'],'A','B','a','b');
    end
end

tic
for i = 1:nt

    if i<=T_stop*nt

    % === Diffusion ===
    % auxiliary variables
    % C = A+B, cell concentration
    C = A+B;
    % XA = A/C, molar ratio
    XA = A./(C+epsilon);
    XB = B./(C+epsilon);

    % dA = Nabla(XA*Nabla(C))
    % axial part
    dA =  theta*D*((MppX*XA).*(MmpX*C) - (MpmX*XA).*(MmmX*C) + ...
    (MppY*XA).*(MmpY*C) - (MpmY*XA).*(MmmY*C));
    dB =  theta*D*((MppX*XB).*(MmpX*C) - (MpmX*XB).*(MmmX*C) + ...
    (MppY*XB).*(MmpY*C) - (MpmY*XB).*(MmmY*C));
    if theta < 1
        % diagonal part
        dA = dA + (1-theta)*D*((Mpp1*XA).*(Mpp2*C)+(Mpn1*XA).*(Mpn2*C)+ ...
            (Mnp1*XA).*(Mnp2*C)+(Mnn1*XA).*(Mnn2*C));
        dB = dB + (1-theta)*D*((Mpp1*XB).*(Mpp2*C)+(Mpn1*XB).*(Mpn2*C)+ ...
            (Mnp1*XB).*(Mnp2*C)+(Mnn1*XB).*(Mnn2*C));
    end

    % update the concentrations
    A = A + (1-kS)*dA*dt;
    B = B + (1-kS)*dB*dt;

    % avoid negative values
    A(A<0) = 0;
    B(B<0) = 0;

    % interactions
    if chiAB ~= 0

        % dA = Nabla(A*Nabla(B))
        % axial part
        dA =  theta*chiAB*D*((MppX*A).*(MmpX*B) - (MpmX*A).*(MmmX*B) + ...
            (MppY*A).*(MmpY*B) - (MpmY*A).*(MmmY*B));
        dB =  theta*chiAB*D*((MppX*B).*(MmpX*A) - (MpmX*B).*(MmmX*A) + ...
            (MppY*B).*(MmpY*A) - (MpmY*B).*(MmmY*A));
        if theta < 1
            % diagonal part
            dA = dA + (1-theta)*chiAB*D*((Mpp1*A).*(Mpp2*B)+(Mpn1*A).*(Mpn2*B)+ ...
                (Mnp1*A).*(Mnp2*B)+(Mnn1*A).*(Mnn2*B));
            dB = dB + (1-theta)*chiAB*D*((Mpp1*B).*(Mpp2*A)+(Mpn1*B).*(Mpn2*A)+ ...
                (Mnp1*B).*(Mnp2*A)+(Mnn1*B).*(Mnn2*A));
        end

        % update the concentrations
        A = A + dA*dt;
        B = B + dB*dt;

        % avoid negative values
        A(A<0) = 0;
        B(B<0) = 0;

    end

    % non cross diffusive term
    if kS ~= 0
        A = A + D*Laplace*A*dt*kS;
        B = B + D*Laplace*B*dt*kS;
    end

    end


    % amino acids
    switch straintype
        case 'WT'
        otherwise
            % a = a + D2*Laplace*a*dt;
            % b = b + D2*Laplace*b*dt;

            % amino acid diffusion:
            % impl: L(U*c) = c
            % x:expl, y:impl
            a = Lyy\(Aexx*a);
            a = Uyy\a;
            b = Lyy\(Aexx*b);
            b = Uyy\b;
            % x:impl, y:expl
            a = Lxx\(Aeyy*a);
            a = Uxx\a;
            b = Lxx\(Aeyy*b);
            b = Uxx\b;
    end

    % === Reactions ===
   
    switch straintype
        case 'WT'
            dA = (kA*A.*(1-A-kAB*B))*dt;
            dB = (kB*B.*(1-B-kBA*A))*dt;

            % stop new colony growth if the cell concentration is low
            if i>T_stop*nt
                freeze = (A+B<.1);
                dA(freeze) = 0;
                dB(freeze) = 0;
            end

            % updating the concentrations
            A = A + dA;
            B = B + dB;

        otherwise
            % ODE
            dA = (kA*A.*(b./(1+b).*(1-A)-kAB*B.*a./(1+a)))*dt;
            dB = (kB*B.*(a./(1+a).*(1-B)-kBA*A.*b./(1+b)))*dt;

            da = (kAa*A-kBa*a.*B)*dt;
            db = (kBb*B-kAb*b.*A)*dt;

            % stop new colony growth if the cell concentration is low
            if i>T_stop*nt
                freeze = (A+B<.1);
                dA(freeze) = 0;
                dB(freeze) = 0;
            end

            A = A + dA;
            B = B + dB;
            a = a + da;
            b = b + db;
    end

    % plot the result time to time
    if rem(i,nt/n_plot) == 0

        % remaining time:
        disp([int2str(i/nt*100) '%, estimated reaming time: ' ...
            num2str(toc/i*(nt-i),'%4.2f')])

        set(hC,'ZData',reshape(A+B,[nx1+1,nx2+1]));
        set(hA,'ZData',reshape(A,[nx1+1,nx2+1]));
        set(hB,'ZData',reshape(B,[nx1+1,nx2+1]));

        switch straintype
            case 'WT'
            otherwise
                set(ha,'ZData',reshape(a,[nx1+1,nx2+1]));
                set(hb,'ZData',reshape(b,[nx1+1,nx2+1]));
                set(him,'CData',cat(3, reshape(B,[nx1+1,nx2+1]), reshape(B,[nx1+1,nx2+1]), reshape(A,[nx1+1,nx2+1])))
        end
        drawnow

        % save timelapse images if necessary
        if timelapse==true

            % store yellow ratio
            ratio(1+i/(nt/n_plot)) = sum(B,"all")/(sum(B,"all")+sum(A,"all"));

            if rem(i,nt/10) == 0
                hf = figure;
                yellowBlueImage = cat(3, reshape(B,[nx1+1,nx2+1]), reshape(B,[nx1+1,nx2+1]), reshape(A,[nx1+1,nx2+1]));
                surf(linspace(0,L2,nx2+1),linspace(0,L1,nx1+1),reshape(A+B,[nx1+1,nx2+1]),yellowBlueImage);
                shading interp
                view(2)
                % imagesc(yellowBlueImage)
                axis("equal","tight","off")
                add_scalebar(L2);
                if save_images == true
                    exportgraphics(gcf,[savingName '_timelapse_T_' num2str(i*dt) '_.pdf'],'Resolution',300, 'ContentType', 'vector')
                    save([savingName '_timelapse_T_' num2str(i*dt) '.mat'],'A','B','a','b','nx1','nx2');
                end
                close(hf)
            end
        end

    end

end
toc

%% convert red-green to yellow-blue


yellowBlueImage = cat(3, reshape(B,[nx1+1,nx2+1]), reshape(B,[nx1+1,nx2+1]), reshape(A,[nx1+1,nx2+1]));

figure
hs = surf(linspace(0,L2,nx2+1),linspace(0,L1,nx1+1),reshape(A+B,[nx1+1,nx2+1]),yellowBlueImage);
shading interp
view(2)
% imagesc(yellowBlueImage)
axis("equal","tight","off")

switch simtype
    case 'lawn'
        switch straintype
            case 'WT'
                hold on
                hv = voronoi(col,row,'red');
                for i = 1:2
                    set(hv(i),'LineWidth',2)
                    hv(i).ZData = ones(size(hv(i).XData)) * 2;
                    % convert to "real" space
                    hv(i).XData = (hv(i).XData-1)*h;
                    hv(i).YData = (hv(i).YData-1)*h;
                end
        end
    case 'colony'
        % draw initial coffee ring
        theta = linspace(0, 2*pi, 300);

        % Circle center
        cx = round(L2/2);
        cy = round(L1/2);

        % Circle coordinates
        x = cx + R_coffee*cos(theta);
        y = cy + R_coffee*sin(theta);

        % Elevation (above z = 1 surface)
        z = 1.01 * ones(size(theta));   % slightly above 1

        hold on
        plot3(x, y, z, 'r', 'LineWidth', 2)
end

add_scalebar(L2);
drawnow

if save_images == true
    exportgraphics(gcf,[savingName '.pdf'],'Resolution',300, 'ContentType', 'vector')
    save([savingName '.mat'],'A','B','a','b','nx1','nx2','kA','kB','kS','kAa','kBb','kAb','kBa','D','D2','kAB','kBA','nt','L1','T','c0','coffee_ratio','init_noise','init_noise_coffee','T_stop','theta','ratioA','chiAB');
end

%% plot yellow ratio for timelapse
if timelapse == true

    time_points = linspace(0,T,n_plot+1);

    figure
    plot(time_points,ratio,'-','MarkerFaceColor','#0072BD','LineWidth',2)
    set(gca,'LineWidth',1.5,'FontSize',16)
    xlabel('\boldmath $t$','FontSize',18,'Interpreter','latex')
    ylabel('\boldmath $x_{\textrm yellow}$','FontSize',18,'Interpreter','latex')
    % set(gca,'YLim',[0,1])

    axis square

    if save_images == true
        exportgraphics(gcf,['output/' simtype '/timelapse_ratio.pdf'],'Resolution',300)
        save(['output/' simtype '/timelapse_ratio.mat'],'time_points','ratio')
    end
end
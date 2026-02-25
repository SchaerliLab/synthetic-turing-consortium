%% checking the spatial stability of the system
clc
clear
close all
%% The model
clear

% The parameter what we want to change: 'D', 'kS', 'chi'
name = 'D';

% dA/dt = (1-kS)*Nabla(D1*A*Nabla(ln(A+B))) + kS*D1*Laplace(A) + kA*A*((1-kAA*A)*b^n/(1+b^n)-kAB*B*a^n/(1+a^n));
% dB/dt = (1-kS)*Nabla(D1*B*Nabla(ln(A+B))) + kS*D1*Laplace(B) + kB*B*((1-kBB*B)*a^n/(1+a^n)-kBA*A*b^n/(1+b^n));
% da/dt = D2*Laplace(a) + kAa*A - kBa*a*B
% db/dt = D2*Laplaca(b) + kBb*B - kAb*b*A

kA = 1;
kB = 1;
kAa = 1;    % A -> a
kBb = kAa;  % B -> b
kAb = 1;    % b + A -> A
kBa = kAb;  % a + B -> B

% Hill exponent
n = 1;

% cell diffusion coefficient
D1 = 1;
% amino acid duffusion coefficient
D2 = 100;

kAB = 1.5;% 1.2
kBA = kAB;

% distingusability parameter
kS = 0.01;
% surface interaction
gamma = 0;
% interspecies interaction 
khiAB = 0;
khiAA = 0;
khiBB = khiAA;

% do not touch!
kAA = 1;
kBB = kAA;

syms A B a b k
% we are looking for the non zero solution
assume([A>0,B>0,a>0,b>0])

% parameters what we want to change
switch name
    case 'D'
        syms D2 positive
    case 'kS'
        syms kS positive
    case 'chi'
        syms khiAB positive
end

% the model
eq = [kA*A*(b^n/(1+b^n)-kAA*A*b^n/(1+b^n)-kAB*B*a^n/(1+a^n)),...
    kB*B*(a^n/(1+a^n)-kBB*B*a^n/(1+a^n)-kBA*A*b^n/(1+b^n)),...
    kAa*A-kBa*a*B,...
    kBb*B-kAb*b*A];

% find the fixed points
s = solve(eq,[A,B,a,b]);

% calculate the Jacobian
J = jacobian(eq,[A,B,a,b]);

% modify it  with difusion
J(1,1) = J(1,1) - (1-kS)*D1*A/(A+B)*k^2 - kS*D1*k^2 - D1*khiAA*A*k^2;
J(2,2) = J(2,2) - (1-kS)*D1*B/(A+B)*k^2 - kS*D1*k^2 - D1*khiBB*B*k^2;
J(3,3) = J(3,3) - D2*k^2;
J(4,4) = J(4,4) - D2*k^2;
% cross diffusion terms
J(1,2) = J(1,2) - (1-kS)*D1*A/(A+B)*k^2 - D1*khiAB*A*k^2;
J(2,1) = J(2,1) - (1-kS)*D1*B/(A+B)*k^2 - D1*khiAB*B*k^2;

% the range in which we change the parameters
switch name
    case 'D'
        data = logspace(0,2,10);
        xmax = 5e0;
    case 'kS'
        data = linspace(0,1,10);
        xmax = 1e0;
    case 'chi'
        data = linspace(0,-1e0,10);
        xmax = 1e0;
    case 'uptake'
        data = logspace(-1,1,10);
        xmax = 5e0;
end


figure
hold on
xmin = 0e-2;

tic
for i = 1:numel(data)

    % changing the given parameter
    switch name
        case 'D'
            D2 = data(i);
            JJ = subs(J,'D2',D2);
        case 'kS'
            kS = data(i);
            JJ = subs(J,'kS',kS);
        case 'chi'
            khiAB = data(i);
            JJ = subs(J,'khiAB',khiAB);
    end

    n_fix = 1;
    % evaluate it at the fixed point
    JJ = subs(JJ,A,double(s.A(n_fix)));
    JJ = subs(JJ,B,double(s.B(n_fix)));
    JJ = subs(JJ,a,double(s.a(n_fix)));
    JJ = subs(JJ,b,double(s.b(n_fix)));

    % eigen values
    e = eig(JJ);
    % e = simplify(eig(JJ));
    % disp(e)

    % eigenvalues in the function of the wavenumber
    eigenvalues = matlabFunction(e);

    %     plot(k,calc_maxreal_lambda(D,k,k_Ab,k_aB,k_bA,K_Ab,K_Ba),'LineWidth',2,'Color',[(1/3+2*i/(3*numel(vals))) 0 0])
    % red shades
    %     fplot(@(x)max(real(eigenvalues(x))),[xmin,xmax],'LineWidth',2,'Color',[(1/3+2*i/(3*numel(data))) 0 0])
    fplot(@(x)max(real(eigenvalues(x))),[xmin,xmax],'LineWidth',2,'Color',[(i/(numel(data))) 0 ((numel(data)-i)/(numel(data)))])

end
toc

line([xmin,xmax],[0,0],'LineWidth',2,'Color','k','LineStyle','--')
xlabel('\boldmath$k$','Interpreter','latex','FontSize',18)
ylabel('\boldmath$\max\{\Re(\lambda)\}$','Interpreter','latex','FontSize',18)
set(gca,'FontSize',16)
set(gca,'LineWidth',1.5)
ytickformat('%.1f')
xtickformat('%.1f')

% create title
switch name
    case 'D'
        hl = legend(num2str(log10(data).','%.2f'));
        title(hl,'\boldmath$\log_{10}(D^\prime)$','Interpreter','latex')
    case 'kS'
        hl = legend(num2str(data.','%.2f'));
        title(hl,'\boldmath$\epsilon$','Interpreter','latex')
        axis square
    case 'chi'
        hl = legend(num2str(data.','%.2f'));
        % title(hl,'\boldmath$\chi_{AB}$','Interpreter','latex')
        title(hl,'\boldmath$\chi$','Interpreter','latex')
        axis square
end

set(hl,'Location','eastoutside')

% create output directory
if ~exist('output', 'dir')
    mkdir('output');
end
exportgraphics(gcf,['output/' name '.pdf'],'Resolution',300)
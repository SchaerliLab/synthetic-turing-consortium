%% creating the color code for the truecolor images
clc
clear
close all

%% A, B in [0,1]

% resolution
n = 1000;

[A,B] = meshgrid(linspace(0,1,n),linspace(0,1,n));

% the maximum cel concentration is one: (A+B) <= 1
A(A+B>1) = nan;
B(isnan(A)) = nan;

% truecolor mage
yellowBlueImage = cat(3, B, B, A);

% create the figure
figure
hs = surf(A,B,A+B,yellowBlueImage);
shading interp
view(2)
% imagesc(yellowBlueImage)
axis("equal","tight")
grid off
set(gca, 'Layer', 'top');
set(gca,'LineWidth',1.5,'FontSize',16)
xlabel('\bf A','FontSize',18,'Interpreter','latex')
ylabel('\bf B','FontSize',18,'Interpreter','latex')

% add an extra line for the maximum value
% line([0,1],[1,0],'Color','r','LineWidth',3)
hold on
plot3([0,1],[1,0],[10,10],'r','LineWidth',3)


exportgraphics(gcf,'output/colors.pdf','Resolution',300)%,'ContentType', 'vector')
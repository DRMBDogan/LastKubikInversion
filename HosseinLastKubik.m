% This is for 2D weighted compact gravity inversion 
% Dr.Mustafa Berkay Dogan
% mbdgn89@gmail.com or doganmus@itu.edu.tr
%%

%% NOTES
% Please contact mbdgn89@gmail.com or doganmus@itu.edu.tr for any question
% Please be sure that data files include 3 columns (X-Y-data) and order
% considering first column (X from smaller to bigger values)
%%

clear all; close all; clc;
set(0, 'DefaultAxesFontName', 'Times', 'defaultAxesFontSize',12);

inputMode = 1;  % set 1 if you generate profile from contour map OR 
                % set 2 if you load a AB profile data 

coor = [145 370 380 10 ; 5 5 432 382 ; 6 120 432 382 ; 35 389 358 3 ; 425 390 430 0 ; 0 390 440 0]; % ; 9 341 430 9 ];
in = 2;
                
add_eq = 1;     % earthquake file for the sections
if add_eq == 1
    loaddataname = sprintf('sectionE%d.dat', in);
    eqdata = load(loaddataname);
end
                
if inputMode == 1
    g = load('Isostatic10kmUpward.dat'); % gravity data file
    z = g(:,3);
    xy = g(:,1:2);
    lngt = length(z);
    step = 350;   % total grid size on x direction  
    xmax = xy(lngt,1);
    ymax = xy(lngt,2);
    
    if xy(1,1) == xy(2,1)
        inx=1;
        while xy(inx,1) == xy(inx+1,1)
            inx = inx+1;
        end
        iny = inx;
        inx = lngt/inx;
    elseif xy(1,2) == xy(2,2)
        iny=1;
        while xy(iny,2) == xy(iny+1,2)
            iny = iny+1;
        end
        inx = iny;
        iny = lngt/iny;
    end
    
    X = linspace(xy(1,1),xy(lngt,1),inx);
    Y = linspace(xy(1,2),xy(lngt,2),iny);
    
    figX1 = figure;
    ZZ = reshape(z,iny,inx);
    
    contourf(X,Y,ZZ,100,'edgecolor','none');
    hold on;
    xlabel('X [km]','fontsize',12); ylabel('Y [km]','fontsize',12);
    title('Generate an AB Profile...','fontsize',12);
    grid on;
    colormap jet
    cbar = colorbar;
    cbar.Title.String = " ";
    set(gca,'DataAspectRatio',[1 1 1])
    
%     [xp1,yp1] = ginput(1); % please uncomment to set AB locations using mouse
    xp1 = coor(in,1); %9;430; % if you uncomment above line, please comment this line
    yp1 = coor(in,2); %341;380; % if you uncomment above line, please comment this line
    plot(xp1,yp1,'*','linewidth',2)
    text(xp1-xmax*0.035,yp1+ymax*0.035,'A')
%     [xp2,yp2] = ginput(1); % please uncomment to set AB locations using mouse
    xp2 = coor(in,3); % if you uncomment above line, please comment this line
    yp2 = coor(in,4); % if you uncomment above line, please comment this line
    plot(xp2,yp2,'*','linewidth',2)
    text(xp2+xmax*0.02,yp2+ymax*0.02,'B')
    xp = [xp1 xp2];
    yp = [yp1 yp2];
    plot(xp,yp,':k','linewidth',2)
    
    minx = min([xp1 xp2]);
    miny = min([yp1 yp2]);
    angle = atand((yp2-yp1)/(xp2-xp1));
    lr = linspace(0,sqrt((yp2-yp1)^2+(xp2-xp1)^2),step).';
    lxy = lr.*[cosd(angle) sind(angle)] + [xp1 yp1];
    
    [X1,Y1] = ndgrid(X,Y);
    F = griddedInterpolant(X1,Y1,ZZ','cubic');
    [X2,Y2] = ndgrid(lxy(:,1),lxy(:,2));
    Zinterp = F(X2,Y2);
    Zinterp = reshape(Zinterp,step,step);
    % interpolate
    Zinterp = interp2(lxy(:,1),lxy(:,2),Zinterp,lxy(:,1),lxy(:,2));
    hold on;
    figX2 = figure;
    plot(lr,Zinterp,'-k','linewidth',2);
    xlim([min(lr) max(lr)])
    hold on; grid on; grid minor;
    xlabel('X [km]','fontsize',12);
    ylabel('Z [km]','fontsize',12);
    title('A-B Cross-section','fontsize',12);
    
    g1 = [lr Zinterp];
    
    delete AB_Section.dat
    save('AB_Section.dat', 'g1', '-ascii');

elseif inputMode == 2
    g1 = load('Model_AB_Section.dat');      % nx2 gravity matrix
end

%% 
%inputs

xmin = 0; % set considering inversion grid format
zmax = 80; % set considering inversion grid format
zmin = 0.1; % set considering inversion grid format
stepx = step;
% below for graph limits
zlimmin = 5; % set to eliminate visual border effect (pls send e-mail for furter info)
zlimmax = 20; % set considering target dept level (pls send e-mail for furter info)
xlimmin = 20; % set to eliminate visual border effect (pls send e-mail for furter info)
xlimmax = round(g1(length(g1(:,1)),1))-xlimmin;
deltarho = 2.6;%1.2;%2.3;%2.4; % conversion from density differences map to density map
%%

xlength = length(g1(:,1));
xmax = round(g1(xlength,1));
x_orig = linspace(xmin,xmax,xlength);%g1(:,1);
grv_orig = g1(:,2);
Px = x_orig; %g1(:,1);%linspace(xmin,xmax+xmin,xlength);
b = (xmax-xmin)/(stepx);
stepz = round((zmax-zmin)/b);
h = (zmax-zmin)/(stepz);
xcub = linspace(xmin+b/2,xmax-b/2,stepx);    % cubic grid location
zcub = linspace(zmin+h/2+0.0000001,zmax-h/2+0.0000001,stepz);    % cubic grid depth


G = 6.673;    	% Gravitational constant [m3/(kg.s2)]
%n = 0.001;      % a sufficiently small constant (Last and Kubik, 1983)
Rxj = 0;
Rzj = 0;
Raj = 0;
for xi=1:length(Px) %xi
    
    blckno = 0;
    for zj=1:length(zcub)
        for xj=1:length(xcub) % xj
            r1 = sqrt((zcub(zj)-h/2)^2 + (Px(xi) - xcub(xj)+(b/2))^2);
            r2 = sqrt((zcub(zj)+h/2)^2 + (Px(xi) - xcub(xj)+(b/2))^2);
            r3 = sqrt((zcub(zj)-h/2)^2 + (Px(xi) - xcub(xj)-(b/2))^2);
            r4 = sqrt((zcub(zj)+h/2)^2 + (Px(xi) - xcub(xj)-(b/2))^2);
            theta1 = atan(Px(xi)-xcub(xj)+(b/2))/(zcub(zj)-(h/2));
            theta2 = atan(Px(xi)-xcub(xj)+(b/2))/(zcub(zj)+(h/2));
            theta3 = atan(Px(xi)-xcub(xj)-(b/2))/(zcub(zj)-(h/2));
            theta4 = atan(Px(xi)-xcub(xj)-(b/2))/(zcub(zj)+(h/2));
            blckno = blckno+1;
            A(xi,blckno) = 2*G*((Px(xi)-xcub(xj)+(b/2))*log10((r2*r3)/(r1*r4))+...
                b*log10(r4/r3)-(zcub(zj)+(h/2))*(theta4-theta2)+(zcub(zj)-(h/2))*...
                (theta3-theta1));
            if xj==5 && zj ==4 && xi==50
                %disp('stop') pause here to check
            end
            
        end
    end
end
clear r1 r2 r3 r4 theta1 theta2 theta3 theta4 blckno xj zj xi

in = 0;
for j=1:length(zcub)
    for i=1:length(xcub)
        in = in+1;
        xblck(in) = xcub(i);
        zblck(in) = zcub(j);
    end
end
M = stepx*stepz;
for j=1:M
    Rxj = 0;
    Rzj = 0;
    Raj = 0;
    for i=1:xlength
        Rxj = Rxj + abs(Px(i)-xblck(j));
        Rx(j) = Rxj;
        Rzj = Rzj + zblck(j);
        Rz(j) = Rzj;
        Raj = Raj + A(i,j);
        Ra(j) = Raj;
    end
    
end


% please check the initial parameters below (pls find detailed info in Last
% and Kubik (1983) or send an e-mail to me.
E = 10^(-7);      
alfa = 5;
q = 10^(-7);
er = inf;
er_bfr = -inf;
itr = 0;
while 1 
    itr = itr+1;
    
    if itr == 1
        Wv_inv = eye(M,M);
        We_inv = diag(A*Wv_inv*A');
        v = Wv_inv*A'/(A*Wv_inv*A'+q*We_inv)*grv_orig;
        v_bfr = v;
    else
        for j=1:M
            Wv_inv(j,j) = (abs(v_bfr(j))*Rz(j)*Ra(j)/Rx(j)^alfa)+E;%((abs(v_bfr(j))*Rz(j)*Ra(j))/(Rx(j)^alfa))+E;
        end
        We_inv = diag(A*Wv_inv*A');
        v = Wv_inv*A'/(A*Wv_inv*A'+q*We_inv)*grv_orig;
        v_bfr = v;
        er = sqrt(sum((grv_orig-A*v).^2)/sum((grv_orig).^2));
    end
    if itr == 2 %|| er-er_bfr>0 && itr>2
        break;
    end
    er_bfr = er;
end
disp('WORKING...')
rho_c = v;
d_c = A*rho_c;
densty = reshape(rho_c,stepx,stepz)';
z = zcub(1,:);
x = linspace(Px(1),Px(length(Px)),length(xcub));

RMS = abs(grv_orig-d_c);

fig1 = figure;

subplot(3,1,1),plot(x_orig,RMS, '-k', 'linewidth',2);
pbaspect([16 1 1]);
hold on; grid on; grid minor;
xlim([xlimmin xlimmax]);%xlim([Px(1) Px(length(Px))]);
xlabel('X [km]'); ylabel('RMS Error');

subplot(3,1,2),plot(x_orig,grv_orig,'linewidth',2);
hold on; grid on; grid minor;

subplot(3,1,2),plot(x_orig,d_c,'--r','linewidth',2);
hold on;
xlabel('X [km]'); ylabel('Gravity [mGal]');
xlim([xlimmin xlimmax]);%xlim([Px(1) Px(length(Px))]);
legend('observed','calculated', 'position','best')

subplot(3,1,3);
dz = stepz/(zmax-zmin);
dx = stepx/(xmax-xmin);
zlimmin = round(dz*zlimmin)+1;
zlimmax = round(dz*zlimmax);
xlimmin = round(dx*xlimmin)+1;
xlimmax = round(dx*xlimmax);
pclr=pcolor(x(xlimmin:xlimmax),z(zlimmin:zlimmax),densty(zlimmin:zlimmax,xlimmin:xlimmax)+deltarho);%,200,'edgecolor','none')
hold on;
if add_eq == 1
    plot(eqdata(:,1),eqdata(:,2),'+k', 'linewidth', 0.5);
    hold on;
end
xlabel('X [km]'); ylabel('Depth [km]');
set(pclr, 'EdgeColor', 'none');
axis ij
%ylim([ylimmin ylimmax]);
%axis square
maxylabel = round(max(z(zlimmin:zlimmax)));
minylabel = round(min(z(zlimmin:zlimmax)));
ylabelvaluecount = 4;
set(gca, 'YTick', minylabel:round((maxylabel-minylabel)/ylabelvaluecount):maxylabel)
cbar=colorbar('southoutside');
%cbar.Title.String = "gr/cm_{3}";
set(cbar.XLabel,{'String','Rotation','Position'},{'gr/cm_{3}',0,[0.25 -4]})
caxis([2.6 2.75]);
colormap(jet)   %flipud(jet)
%xlim([0 100]);%xlim([Px(1) Px(length(Px))]);
%axis equal
%set(gca,'DataAspectRatio',[1 1 1])
grid on; hold on;

%% generate 3 column surfer output of the data
in = 0;
for i=1:length(zcub)
    for j=1:length(xcub)
        in = in+1;
        XX(in) = xcub(j);
        YY(in) = zcub(length(zcub)-i+1);
    end
end
%sv_g_z = reshape(rho_c,length(rho_c(:,1))*length(rho_c(1,:)),1);
out = [XX' YY' rho_c];
% delete calculated_densities.dat
% save('calculated_densities.dat', 'out', '-ascii');

saveas(fig1,'HLM_inversion.tiff');
if inputMode == 1
    saveas(figX1,'AB_Section_Map.tiff');
end
clc
format short g
RMS_error = sum(RMS)/stepx
maxRMS = max(RMS)
minRMS = min(RMS)

disp('DONE!')

clc;
clear;

% Constants
mpi = 139;
mk = 497.6;
fpi = 93;
fk = 115;
d = 0.064;
alphas = 0.5;
mN = 939;
dV = 1/6;
mv = 783;
mu0 = 4;
md0 = 7;
ms0 = 150;

k_omega = 3.59284;

% Input files
files = {
'file_eta0_T0_fs0.txt'
'file_eta0_T100_fs0.txt'
'file_eta3_T0_fs0.txt'
'file_eta3_T100_fs0.txt'
};

% Output files
outfiles = {
'Vmass_omegaE0_T0.txt'
'Vmass_omegaE0_T100.txt'
'Vmass_omegaE3_T0.txt'
'Vmass_omegaE3_T100.txt'
};

% Plot styles
styles = {'--r',':k','-.b','m'};

% Legend labels
labels = {
'$I_a = 0.0,\ T=0$'
'$I_a = 0.0,\ T=100$'
'$I_a = 0.3,\ T=0$'
'$I_a = 0.3,\ T=100$'
};

figure
hold on

for k = 1:length(files)

    % Load data
    data = readmatrix(files{k});

    rhoB  = data(:,5);
    sigma = data(:,10);
    zeta  = data(:,11);
    delta = data(:,12);
    chi   = data(:,13);
    rho_n = data(:,7);
    m_n   = data(:,23);

    % Condensates
    uu0 = 0.5 * mpi^2 * fpi .* (sigma + delta);
    dd0 = 0.5 * mpi^2 * fpi .* (sigma - delta);

    a1 = (1 - d) * chi.^4;
    gg0 = (8/9) * a1;

    c0 = 1 + (alphas/pi);
    c1 = -3*(mu0^2 + md0^2);
    c2 = (pi^2/3).*gg0 + 4*pi^2.*(uu0 + dd0);

    N = length(rhoB);
    m_star = zeros(N,1);

    for i = 1:N

        Pi_0 = rho_n(i)/(4*m_n(1));

        equations = @(y)[
            y(1)^2 - (y(2)^2*c0*0.5 - c2(i))/(c0*y(2)+c1-(12*pi^2*Pi_0/dV));
            y(1)^2 - (y(2)^3*c0*0.33 - alphas*(pi^3)*(448/81)*k_omega*((uu0(i)/mu0)^2 + (dd0(i)/md0)^2))/(y(2)^2*c0*0.5 - c2(i))
        ];

        y0 = [5 1e6];

        options = optimoptions('fsolve','Display','off');
        y_sol = fsolve(equations,y0,options);

        m_star(i) = y_sol(1);

    end

    % Save data
    writematrix(m_star,outfiles{k});

    % Plot
    plot(rhoB,m_star,styles{k},'LineWidth',2)

end

ylabel('m_v^*')
title('m_\omega^* vs \rho_B / \rho_0')

legend(labels,'Interpreter','latex','FontSize',12,'Location','best')
legend boxoff
%xfile = 'file_eta0_T0_fs0.txt';     % common x-axis file
%x = readmatrix(xfile);
%rhoB = x(:,5);
Q2_values   =0.001:0.05:10;

%% Y DATA FILES ()
yfiles = {

% -------- Proton electric --------
'21marchNEWProton_elec_DR_T0R0ETA0.txt'
'21marchNEWProton_elec_DR_T0RnotETA0.txt'
'21marchNEWProton_elec_DR_T0R3notETA0.txt'
'21marchNEWProton_elec_DR_T0RnotETA3.txt'
'21marchNEWProton_elec_DR_T0R3notETA3.txt'

% -------- Proton magnetic --------
'proton_m_DRE0T0R0.txt'
'proton_m_DRE0T0Rnot0.txt'
'proton_m_DRE0T0R3not0.txt'
'proton_m_DRE3T0Rnot0.txt'
'proton_m_DRE3T0R3not0.txt'

% -------- Neutron electric --------
'21marchNEWNeutron_Elec_DR_T0R0ETA0.txt'
'21marchNEWNeutron_Elec_DR_T0RnotETA0.txt'
'21marchNEWNeutron_Elec_DR_T0R3notETA0.txt'
'21marchNEWNeutron_Elec_DR_T0RnotETA3.txt'
'21marchNEWNeutron_Elec_DR_T0R3notETA3.txt'

% -------- Neutron magnetic --------
'21marchNEWNeutron_Mag_DR_T0R0ETA0.txt'
'21marchNEWNeutron_Mag_DR_T0RnotETA0.txt'
'21marchNEWNeutron_Mag_DR_T0R3notETA0.txt'
'21marchNEWNeutron_Mag_DR_T0RnotETA3.txt'
'21marchfinalNEWNeutron_Mag_DR_T0R3notETA3.txt'


};

%% LEGEND LABELS

legend_labels = {
'\eta = 0, \rho_b=0'
'\eta = 0, \rho_b=\rho_0'
'\eta = 0, \rho_b=3\rho_0'
'\eta = 0.3, \rho_b=\rho_0'
'\eta = 0.3, \rho_b=3\rho_0'
};

%% COLORS

colors = [
0   0   0.6      % dark blue
0   0   0        % black
1   0   0        % red
1   0   1        % magenta
0   0.6 0        % dark green
];

linestyle = {
'-'      % solid
'--'     % dashed 1.5
':'      % dotted
'-.'     % dash-dot
'--'  % dashed with mo


};

%titles = {'\rho','\omega','\phi'};

%% FIGURE
Qp = [1.75, 2.50, 3.25 ,4.00];

% Mean values of G_P / G_V
GP_GV = [1.052,1.014,0.967,0.923 ];

% Corresponding ± errors (uncertainties)
err = [0.026,0.017,0.031,0.048];
err_long1 = 1 * err;
%figure('Units','normalized','Position',[0.2 0.2 0.35 0.35])
Qp1 = [0.15, 0.30, 0.45 ,0.60, 0.75, 1.00 ,1.25, 1.50 ,1.75, 2.00, 2.50, 3.00 ,4.00, 5.00, 6.00, 7.00, 9.70];

% Mean values of G_P / G_V
GP_GV1 = [0.952 ,0.947, 0.971, 0.989, 1.013, 1.022, 1.035, 1.040, 1.054, 1.035, 1.048, 1.043, 1.023, 1.011, 0.986, 0.958, 0.879 ];

% Corresponding ± errors (uncertainties)
err1 = [0.014, 0.010 ,0.009, 0.007, 0.008, 0.009, 0.008, 0.010, 0.006, 0.010, 0.006, 0.007, 0.008, 0.009, 0.012, 0.017,0.097];
err_long11 = 1 * err1;
%t = tiledlayout(1,3,'TileSpacing','compact');
%tiledlayout(1,3,'TileSpacing','compact')
%% PLOTTING
Qp2 = [0.65 0.91 2.20 2.75 3.75 4.20 5.20 ];
GP  = [0.968 1.028 1.050 1.055 1.044 1.012 1.007 ];
err1a = [0.032 0.019 0.016 0.010 0.015 0.012 0.032 ];
err_longa = 1 * err1a; % increased length of vertical line

figure('Units','normalized','Position',[0.2 0.2 0.3 0.5])
t = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
h = gobjects(1,5);
for g = 1:4
    
    nexttile
    hold on
    box on
    
    for j = 1:5
        
        idx = (g-1)*5 + j;
        
        y = readmatrix(yfiles{idx});
        y1 = y(:,2);   
        %n = min(length(Q2_values), length(y));
        x1= y(:,1);


       if j == 5
    lw = 2.5;   % thicker line for 5th curve
       elseif j==3
           lw=2.0
       else
    lw = 1.2;
end

if g == 1
    h(j) = plot(x1,y1,...
        'Color',colors(j,:),...
        'LineStyle',linestyle{j},...
        'LineWidth',lw);
else
    plot(x1,y1,...
        'Color',colors(j,:),...
        'LineStyle',linestyle{j},...
        'LineWidth',lw);
end

        
    end
    % -------- Experimental error bars (ONLY for subplot a) --------
if g == 4
    errorbar(Qp, GP_GV, err_long1, 'o', ...
        'MarkerSize', 4, ...
        'MarkerFaceColor', 'r', ...
        'MarkerEdgeColor', 'r', ...
        'Color', 'r', ...
        'CapSize', 4, ...
        'LineStyle', 'none');   % no connecting line
elseif g==2
       errorbar(Qp1, GP_GV1, err_long11, 'o', ...
        'MarkerSize', 4, ...
        'MarkerFaceColor', 'b', ...
        'MarkerEdgeColor', 'b', ...
        'Color', 'b', ...
        'CapSize', 4, ...
        'LineStyle', 'none');
%elseif g==2
     errorbar(Qp2, GP, err_longa, 's', ...
        'MarkerSize', 4, ...
        'MarkerFaceColor', 'k', ...
        'MarkerEdgeColor', 'k', ...
        'Color', 'k', ...
        'CapSize', 4, ...
        'LineStyle', 'none');
end
    xlabels={' ',' ','Q^2 (GeV^2)','Q^2 (GeV^2)'}
    xlabel(xlabels{g},'FontSize',16,'FontName','Times New Roman','FontWeight','normal','Color',[0 0 0])
    ylabels = {'G_E^*p/ G_D','G_M^*p/\mu*_p G_D','G_E^*n/ G_D','G_M^*n/\mu*_n G_D'};
ylabel(ylabels{g},'FontSize',16,'FontName','Times New Roman','FontWeight','normal','Color',[0 0 0])

    text(0.02,0.05,['(' char(96+g) ')'],...
        'Units','normalized',...
        'FontName','Times New Roman',...
        'FontSize',12,'Color','k')
    text(0.55,0.85,'T = 0 MeV',...
     'Units','normalized',...
     'FontName','Times New Roman',...
     'FontSize',12,...
     'Color','k')

    
    %title(titles{g})
   set(gca,'FontName','Times New Roman','FontSize',11,'XColor','k','YColor','k','LineWidth',1)
    
%ylabel(ylabels{g},'Interpreter','tex','FontWeight','normal','FontSize',16,'FontName','Times New Roman','Color',[0 0 0])
%set(gca,'XColor',[0 0 0],'YColor',[0 0 0])
%text(0.02,0.05,['(' char(96+g) ')'],...
        %'Units','normalized',...
        %'FontName','Times New Roman',...
        %'FontSize',12)
%ylabels = {'{m_{\rho}}','m_{\omega}','m_{\phi}','FontSize',11,'FontName','New Times Roman'};
%ylabel(ylabels{g},'Interpreter','tex')
%legend(legend_labels,'Location','best')
%legend box off;
    
    grid off
 set(gcf,'color','white')   
end
lgd = legend(h,legend_labels);
lgd.Layout.Tile = 'south';
lgd.Orientation = 'horizontal';
lgd.NumColumns = 5;
lgd.Box = 'off';
lgd.FontSize = 10;
%xfile = 'file_eta0_T0_fs0.txt';     % common x-axis file
%x = readmatrix(xfile);
%rhoB = x(:,5);
Q2_values   =0.01:0.05:10;

%% Y DATA FILES ()
yfiles = {

% -------- Proton electric --------
'SigmaEMINUST0R0ETA0.txt'
'SigmaEMINUST0RnotETA0.txt'
'SigmaEMINUST0R3notETA0.txt'
'SigmaEMINUST0RnotETA3.txt'
'SigmaEMINUST0R3notETA3.txt'

% -------- Proton magnetic --------
'SigmaEPLUST0R0ETA0.txt'
'SigmaEPLUST0RnotETA0.txt'
'SigmaEPLUST0R3notETA0.txt'
'SigmaEPLUST0RnotETA3.txt'
'SigmaEPLUST0R3notETA3.txt'

% -------- Neutron electric --------
'SigmaMMINUST0R0ETA0.txt'
'SigmaMMINUST0RnotETA0.txt'
'SigmaMMINUST0R3notETA0.txt'
'SigmaMMINUST0RnotETA3.txt'
'SigmaMMINUST0R3notETA3.txt'

% -------- Neutron magnetic --------
'SigmaMPLUST0R0ETA0.txt'
'SigmaMPLUST0RnotETA0.txt'
'SigmaMPLUST0R3notETA0.txt'
'SigmaMPLUST0RnotETA3.txt'
'SigmaMPLUST0R3notETA3.txt'

%---LambdaE---
'LambdaET0R0ETA0.txt'
'LambdaET0RnotETA0.txt'
'LambdaET0R3notETA0.txt'
'LambdaET0RnotETA3.txt'
'LambdaET0R3notETA3.txt'
%---LambdaM---
'LambdaMT0R0ETA0.txt'
'LambdaMT0RnotETA0.txt'
'LambdaMT0R3notETA0.txt'
'LambdaMT0RnotETA3.txt'
'LambdaMT0R3notETA3.txt'
};

%% LEGEND LABELS

legend_labels = {
'\eta = 0, \rho_b=0'
'\eta = 0, \rho_b=\rho_0'
'\eta = 0, \rho_b=3\rho_0'
'\eta = 0.3, \rho_b=\rho_0'
'\eta = 0.3, \rho_b=3\rho_0'
};

%% COLORS

colors = [
0   0   0.6      % dark blue
0   0   0        % black
1   0   0        % red
1   0   1        % magenta
0   0.6 0        % dark green
];

linestyle = {
'-'      % solid
'--'     % dashed 1.5
':'      % dotted
'-.'     % dash-dot
'--'  % dashed with mo


};

%titles = {'\rho','\omega','\phi'};

%% FIGURE
Qp=[0.009966777,
0.049833887,
0.099667774,
0.159468439,
0.209302326,
0.259136213,
0.3089701,
0.368770764,
0.418604651,
0.488372093,
0.548172757,
0.607973422,
0.677740864,
0.737541528,
0.797342193,
0.867109635,
0.936877076,
1.006644518,
1.066445183,
1.136212625,
1.205980066,
1.265780731]
Gp=[0.966666667,
0.913333333,
0.846666667,
0.78,
0.713333333,
0.673333333,
0.60666666,
0.553333333,
0.513333333,
0.473333333,
0.46,
0.406666667,
0.38,
0.366666667,
0.326666667,
0.3,
0.3,
0.3,
0.26,
0.26,
0.286666667,
0.246666667]

Qp1=[0.009933775,
0.039735099,
0.089403974,
0.129139073,
0.158940397,
0.198675497,
0.29801324,
0.357615894,
0.407284768,
0.466887417,
0.516556291,
0.57615894,
0.645695364,
0.705298013,
0.764900662,
0.824503311,
0.88410596,
0.933774834,
1.013245033,
1.072847682,
1.152317881,
1.261589404]
Gp1=[2.419642857,
2.263392857,
2.151785714,
2.0625,
1.90625,
1.772321429,
1.59375,
1.549107143,
1.4375,
1.348214286,
1.28125,
1.214285714,
1.169642857,
1.058035714,
1.013392857,
0.924107143,
0.901785714,
0.8125,
0.790178571,
0.723214286,
0.700892857,
0.678571429]
Qp2=[0.059602649,
0.109271523,
0.168874172,
0.238410596,
0.30794702,
0.407284768,
0.476821192,
0.546357616,
0.61589404,
0.675496689,
0.745033113,
0.804635762,
0.864238411,
0.93377483,
0.993377483,
1.062913907,
1.122516556,
1.19205298,
1.261589404]
Gp2=[-1.129464286,
-1.040178571,
-0.950892857,
-0.883928571,
-0.839285714,
-0.727678571,
-0.660714286,
-0.616071429,
-0.571428571,
-0.549107143,
-0.526785714,
-0.459821429,
-0.392857143,
-0.392857143,
-0.370535714,
-0.325892857,
-0.28125,
-0.28125,
-0.28125]
Qp3=[1.096345515,
1.156146179,
1.225913621,
1.305647841,
1.375415282,
1.455149502,
1.564784053,
1.624584718,
1.704318937,
1.784053156,
1.863787375,
1.973421927,
2.053156146,
2.162790698,
2.23255814,
2.312292359,
2.401993355,
2.50166113,
2.581395349,
2.6910299,
2.780730897,
2.890365449]
Gp3= [-0.313333333,
-0.286666667,
-0.273333333,
-0.273333333,
-0.233333333,
-0.233333333,
-0.206666667,
-0.206666667,
-0.206666667,
-0.18,
-0.18,
-0.18,
-0.18,
-0.153333333,
-0.153333333,
-0.153333333,
-0.126666667,
-0.126666667,
-0.126666667,
-0.14,
-0.126666667,
-0.126666667]



%figure('Units','normalized','Position',[0.2 0.2 0.35 0.35])
%t = tiledlayout(1,3,'TileSpacing','compact');
%tiledlayout(1,3,'TileSpacing','compact')
%% PLOTTING
figure('Units','normalized','Position',[0.2 0.2 0.3 0.5])
t = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
h = gobjects(1,5);
for g = 1:6
    
    nexttile
    hold on
    box on
    
    for j = 1:5
        
        idx = (g-1)*5 + j;
        
        y = readmatrix(yfiles{idx});
        y1 = y(:,2);   
        %n = min(length(Q2_values), length(y));
        x1= y(:,1);


       if j == 5
    lw = 2.5;   % thicker line for 5th curve
       elseif j==3
           lw=2.0
       else
    lw = 1.2;
end

if g == 1
    h(j) = plot(x1,y1,...
        'Color',colors(j,:),...
        'LineStyle',linestyle{j},...
        'LineWidth',lw);
    
else
    plot(x1,y1,...
        'Color',colors(j,:),...
        'LineStyle',linestyle{j},...
        'LineWidth',lw);
    
end
if g==2
plot(Qp, Gp, 'o', ...
    'MarkerSize', 2, ...
    'MarkerFaceColor', 'b', ...
    'MarkerEdgeColor', 'b', ...
    'LineStyle', 'none');
elseif g==4
plot(Qp1, Gp1, 'o', ...
    'MarkerSize', 2, ...
    'MarkerFaceColor', 'r', ...
    'MarkerEdgeColor', 'r', ...
    'LineStyle', 'none');
elseif g==3
plot(Qp2, Gp2, 'o', ...
    'MarkerSize', 2, ...
    'MarkerFaceColor', 'r', ...
    'MarkerEdgeColor', 'r', ...
    'LineStyle', 'none');
elseif g==1
plot(Qp3, Gp3, 'o', ...
    'MarkerSize', 2, ...
    'MarkerFaceColor', 'r', ...
    'MarkerEdgeColor', 'r', ...
    'LineStyle', 'none');
end      
    end
    xlabels= {' ',' ','','Q^2 (GeV^2)','Q^2 (GeV^2)','Q^2 (GeV^2)'}
    xlabel(xlabels{g},'FontSize',16,'FontName','Times New Roman','FontWeight','normal','Color',[0 0 0])
    ylabels = {'G_{E}^{*\Sigma^{-}}','G_{E}^{*\Sigma^{+}}','G_{M}^{*\Sigma^{-}}','G_{M}^{*\Sigma^{+}}','G_{E}^{*\Lambda}','G_{M}^{*\Lambda}'};
ylabel(ylabels{g},'FontSize',16,'FontName','Times New Roman','FontWeight','normal','Color',[0 0 0])

    text(0.02,0.05,['(' char(96+g) ')'],...
        'Units','normalized',...
        'FontName','Times New Roman',...
        'FontSize',12,'Color','k')
    text(0.12,0.92,'T = 0 MeV',...
     'Units','normalized',...
     'FontName','Times New Roman',...
     'FontSize',12,...
     'Color','k')

    
    %title(titles{g})
  % set(gca,'FontName','Times New Roman','FontSize',11,'XColor','k','YColor','k','LineWidth',1)
   % if g <= 4
   % set(gca,'YScale','log')
%end
xlim([0 2])
%ylabel(ylabels{g},'Interpreter','tex','FontWeight','normal','FontSize',16,'FontName','Times New Roman','Color',[0 0 0])
%set(gca,'XColor',[0 0 0],'YColor',[0 0 0])
%text(0.02,0.05,['(' char(96+g) ')'],...
        %'Units','normalized',...
        %'FontName','Times New Roman',...
        %'FontSize',12)
%ylabels = {'{m_{\rho}}','m_{\omega}','m_{\phi}','FontSize',11,'FontName','New Times Roman'};
%ylabel(ylabels{g},'Interpreter','tex')
%legend(legend_labels,'Location','best')
%legend box off;
    
    grid off
 set(gcf,'color','white')   
end
lgd = legend(h,legend_labels);
lgd.Layout.Tile = 'south';
lgd.Orientation = 'horizontal';
lgd.NumColumns = 5;
lgd.Box = 'off';
lgd.FontSize = 10;

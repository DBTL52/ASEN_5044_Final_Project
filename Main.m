%% 5044 Final Project Main
% This is the main code for the ASEN 5044 Final Project

%% Initialize
clc; clear; close all
tic
set(groot,'DefaultAxesYLimitMethod','padded')
set(groot,'DefaultAxesXLimitMethod','padded')

%% User Booleans
% Have figures in a pop-up window Boolean
figPop = true;

% Save figures Boolean
figSave = false;

% Plot Font Size
fSize = 16;
lWidth = 2;

% Add functions and data path
addpath("Functions")
addpath("Data")

%% Process and save data
whos -file Data\orbitdeterm_finalproj_KFdata.mat
load Data\orbitdeterm_finalproj_KFdata.mat

%% Linearize system
% Set Givens and Inital Conditions
r_0 = 6678;  mu = 398600;
X_0 = r_0;
Y_0 = 0;
dX_0 = 0;
dY_0 = r_0 * sqrt(mu/r_0^3);
x0 = [X_0;dX_0;Y_0;dY_0]; % inital state

% Get CT Matrices
[A,B,C,D,Gamma] = CTMatrices(X_0,Y_0,dX_0,dY_0,0,1);

% Find Linearized DT system
[F,G,H,M,Omega] = linearizeDTMatrices(X_0,Y_0,dX_0,dY_0,0,10,1);

% Simulate Dynamics (Q1c)
dx0 = [0;0.075;0;-0.021];
[xla,xnl,dxla,dxnl,xnom,yla,ynl,~] = ...
    SimulateDynamics(X_0,Y_0,dX_0,dY_0,dx0,false);

%% Linearized KF
% Set Givens and Inital Conditions
r_0 = 6678;  mu = 398600;
X_0 = r_0;
Y_0 = 0;
dX_0 = 0;
dY_0 = r_0 * sqrt(mu/r_0^3);
Delta_t = 10;

% Run Test of inital LKF
LKFSimulatedTestPlots(X_0,Y_0,dX_0,dY_0,Delta_t,Qtrue,Rtrue)

% Process data for LKF
StatIDLA = nan(12,length(ydata)-1);
yk = cell(length(ydata)-1,1);
for idx = 2:length(ydata)
    if isempty(ydata{idx})
        % Save empty data
        StatIDLA(:,idx-1) = nan(12,1);
        yk{idx-1} = [];
    else
        % Get station id and sort
        [satID,ord] = sort(ydata{idx}(end,:));
        % Save station data
        StatIDLA(satID,idx-1) = transpose(satID);
        % Get data
        data = ydata{idx}(1:3,ord);
        % Vectorize and save
        yk{idx-1} = data(:);
    end
end
% Pad the data
yk = [{[]}; yk];
StatIDLA = [nan(12,1), StatIDLA];

% Guessed P_0
P_0 = diag([10^2, 0.1^2, 10^2, 0.1^2]);

% Call LKF
[dx_p,sigma,P_p_vec,K_cell,S_cell,e_cell,time] = ...
     LKF_fun(xnom,[0;0;0;0],yk,Delta_t,P_0,Qtrue,Rtrue,StatIDLA);

% Plot the LKF using Simulated Data
x_p = xnom + dx_p;
figure(name = "State")
tiles = tiledlayout(4,1);
nexttile
plot(time,x_p(1,:),DisplayName="LKF")
hold on
plot(time,xnom(1,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$X$",Interpreter="latex")

nexttile
plot(time,x_p(2,:),DisplayName="LKF")
hold on
plot(time,xnom(2,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$\dot{X}$",Interpreter="latex")

nexttile
plot(time,x_p(3,:),DisplayName="LKF")
hold on
plot(time,xnom(3,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$Y$",Interpreter="latex")

nexttile
plot(time,x_p(4,:),DisplayName="LKF")
hold on
plot(time,xnom(4,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$\dot{Y}$",Interpreter="latex")

xlabel("Time [s]")
title(tiles,"LKF Using Given Data")

% Save figure
figName = get(gcf,"Name");
saveas(gcf, pwd + "\Figures\" + figName + ".png")

figure(name="Residuals")
tiles = tiledlayout(4,1);
nexttile
plot(time,dx_p(1,:))
title("$\delta X$",Interpreter="latex")

nexttile
plot(time,dx_p(2,:))
title("$\delta\dot{X}$",Interpreter="latex")

nexttile
plot(time,dx_p(3,:))
title("$\delta Y$",Interpreter="latex")

nexttile
plot(time,dx_p(4,:))
title("$\delta\dot{Y}$",Interpreter="latex")

xlabel("Time [s]")
title(tiles,"LKF Residuals Using Given Data")

% Save figure
figName = get(gcf,"Name");
saveas(gcf, pwd + "\Figures\" + figName + ".png")

%% - NIS -
% Load in Monte Carlo data
load("MCStruct.mat")

% Run sim
dx0 = [0;0.075;0;-0.021];
[~,~,~,~,xnom,~,~,~] = ...
    SimulateDynamics(X_0,Y_0,dX_0,dY_0,dx0,false);

% Guessed P_0 from Monte Carlo
P_0 = MCStruct.it1.P_0;

% Givens and such
a = 0.05;
type = "LKF";
perturb_x0 = zeros(4,1);

% Run NIS and NEES
[bounds,ebar3,ebar6,NEES_ebar,NEES_bounds] = ...
    NIS_NEES(MCStruct,perturb_x0,xnom,P_0,a,Qtrue,Rtrue,type);
% Plot
figure(name="NIS3")
plot(ebar3,'o'); hold on
plot(bounds(1,:),'r--'); plot(bounds(2,:),'r--'); hold off

figure(name="NIS6")
plot(ebar6,'x'); hold on
plot(bounds(3,:),'r--'); plot(bounds(4,:),'r--'); hold off

figure(name = "NEESE")
plot(NEES_ebar,'o')
hold on
yline(NEES_bounds(1),'k--')
yline(NEES_bounds(2),'k--')
hold off

%% Extended KF
% Process data for LKF
StatIDLA = nan(12,length(ydata)-1);
yk = cell(length(ydata)-1,1);
for idx = 2:length(ydata)
    if isempty(ydata{idx})
        % Save empty data
        StatIDLA(:,idx-1) = nan(12,1);
        yk{idx-1} = [];
    else
        % Get station id and sort
        [satID,ord] = sort(ydata{idx}(end,:));
        % Save station data
        StatIDLA(satID,idx-1) = transpose(satID);
        % Get data
        data = ydata{idx}(1:3,ord);
        % Vectorize and save
        yk{idx-1} = data(:);
    end
end
% Pad the data
yk = [{[]}; yk];
StatIDLA = [nan(12,1), StatIDLA];

% EKF
[x_p,sigma,P_p_vec,K_cell,S_cell,e_cell,time] = ...
     EKF_fun(x0,yk,Delta_t,P_0,Qtrue,Rtrue,StatIDLA);

% Plot the stuff
figure(name = "State_EKF")
tiles = tiledlayout(4,1);
nexttile
plot(time,x_p(1,:))
title("$X$",Interpreter="latex")
    
nexttile
plot(time,x_p(2,:))
title("$\dot{X}$",Interpreter="latex")

nexttile
plot(time,x_p(3,:))
title("$Y$",Interpreter="latex")

nexttile
plot(time,x_p(4,:))
title("$\dot{Y}$",Interpreter="latex")

xlabel("Time [s]")
title(tiles,"EKF Using Given Data")

% Save figure
figName = get(gcf,"Name");
saveas(gcf, pwd + "\Figures\" + figName + ".png")


%% End of code
toc
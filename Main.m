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

% Get CT Matrices
[A,B,C,D,Gamma] = CTMatrices(X_0,Y_0,dX_0,dY_0,0,1);

% Find Linearized DT system
[F,G,H,M,Omega] = linearizeDTMatrices(X_0,Y_0,dX_0,dY_0,0,10,1);

% Simulate Dynamics (Q1c)
[xla,xnl,dxla,dxnl,xnom,yla,ynl,StatIDLA] = SimulateDynamics(X_0,Y_0,dX_0,dY_0);


%% Linearized KF
% Set Givens and Inital Conditions
r_0 = 6678;  mu = 398600;
X_0 = r_0;
Y_0 = 0;
dX_0 = 0;
dY_0 = r_0 * sqrt(mu/r_0^3);
x_norm = [X_0;Y_0;dX_0;dY_0];

Delta_t = 10;

% Guessed P_0
P_0 = diag([10^2, 0.1^2, 10^2, 0.1^2]);

% Get yk
close all
yk = threeD2Cell(yla);

% LKF
perturb_x0 = [0;0.075;0;-0.021];
[dx_p,sigma,P_p_vec,K_cell,S_cell,e_cell,time] = ...
     LKF_fun(xnom,perturb_x0,yk,Delta_t,P_0,Qtrue,Rtrue,StatIDLA);

% Plot the stuff
x_p = xnom(:,2:end) + dx_p;
figure(name = "State")
tiledlayout(4,1)
nexttile
plot(time(2:end),x_p(1,:))
title("$X$",Interpreter="latex")

nexttile
plot(time(2:end),x_p(2,:))
title("$\dot{X}$",Interpreter="latex")

nexttile
plot(time(2:end),x_p(3,:))
title("$Y$",Interpreter="latex")

nexttile
plot(time(2:end),x_p(4,:))
title("$\dot{Y}$",Interpreter="latex")

figure(name="Residuals")
tiledlayout(4,1)
nexttile
plot(time(2:end),dx_p(1,:))
title("$\delta X$",Interpreter="latex")

nexttile
plot(time(2:end),dx_p(2,:))
title("$\delta\dot{X}$",Interpreter="latex")

nexttile
plot(time(2:end),dx_p(3,:))
title("$\delta Y$",Interpreter="latex")

nexttile
plot(time(2:end),dx_p(4,:))
title("$\delta\dot{Y}$",Interpreter="latex")

% NEES and NIS Checks

%% End of code
toc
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

%Rerun MonteCarlo
runMC = 1;

% Plot Font Size
fSize = 16;
lWidth = 2;

% Add functions and data path
addpath("Functions")
addpath("Data")

%% Process and save data
measLabelsCells = readcell("Data\measLabels.csv");
Qtrue = readmatrix("Data\Qtrue.csv");
Rtrue = readmatrix("Data\Rtrue.csv");
tvec = readmatrix("Data\tvec.csv");
ydata = readmatrix("Data\ydata.csv");

% Save into structure
data = struct('Q_true',Qtrue,'R_true',Rtrue,'Time',tvec,'Ydata',ydata,...
    'rho',ydata(1,:),'drho',ydata(2,:),...
    'phi',ydata(3,:),'Station_ID',ydata(4,:));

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
[x,xnl,dx,dxnl] = SimulateDynamics(X_0,Y_0,dX_0,dY_0);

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
P_0 = diag([800^2,1,800^2,1]);

 [x_p,sigma,P_p_vec,K_vec,time,e_y,S_k] = LKF_fun(x_norm,yk,Delta_t,P_0,Q,R);

%% NEES and NIS Checks
% - Generating MonteCarlo
if runMC == 1
maxt = time(end);
N = 100; %Number of MonteCarlo iterations
for i = 1:N
    disp("MC Iteration " + i)
    x0 = chol(P_0,'lower')*randn([4,1]);
    x0_nom = [r_0;0;0;sqrt(mu/r_0)];
    [t,X,meas,vis] = MonteCarloSim(x0+x0_nom,maxt,Delta_t,Qtrue,Rtrue,mu);
    %Saving Data in a Structure
    MCStruct.("it"+i).time = t;
    MCStruct.("it"+i).X = X;
    MCStruct.("it"+i).meas = meas;
    MCStruct.("it"+i).vis=vis;
end
save("MCStruct.mat",'MCStruct')
end

% - NEES Calculation


% - NIS Calculation


%% End of code
toc
%% 5044 Project Main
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

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Part 1c

% setup simulation
t = 0:10:1400; % Time vector (s)
mu = 398600;
dx = zeros(4, length(t)); % preallocate perturbation state vector
dx(:, 1) = [0,0.075,0,-0.021]; % initalize perturbation (match provided solution
% to compare)
u = zeros(2, length(t));
xnom = zeros(4, length(t)); 
xnom(:,1) = [X_0,dX_0,Y_0,dY_0];

% Compute perturbation states over time
for i = 2:length(t)
dx(:, i) = F*dx(:, i - 1) + G*u(:, i);
xnom(:, i) = F*xnom(:, i - 1) + G*u(:, i);
end
% Compute total states over time
x = xnom + dx;

% Define nonlinear model as anonymous function with no process noise
xdot = @(x, u) [x(2);
-mu*x(1)/((x(1)^2)+x(3)^2)^1.5 + u(1);
x(4);
-mu*x(3)/((x(1)^2)+x(3)^2)^1.5 + u(2)];
% Define initial total state
x0 = xnom(:, 1) + dx(:, 1);

% Define wrapper function for use in ODE45
xdotwrap = @(t, x) xdot(x, [0; 0]);
% Compute total state using ODE45
options = odeset('RelTol', 5e-14); % Set ODE45 options
[tout, xnl] = ode45(xdotwrap, t, x0, options);
xnl = xnl'; % Take transpose so that dimensions mat
% Compute pert
dxnl = xnl - xnom;

% plot
state_labels = {'X (km)','Xdot(km/s)', 'Y (km)','Ydot(km/s)'};
Data_labels = {'rho^{i} (km)','rhodot^{i} (km/s)', '\phi^{i} (rad)','Visible Station ID'};
Perturb_labels = {'\deltaX (km)','\deltaXdot(km/s)', '\deltaY (km)','\deltaYdot(km/s)'};
figure;
for k = 1:4
    subplot(4, 1, k);
    plot(t, xnl(k,:), 'b-');
    grid on; 
    xlabel('Time (sec)'); ylabel(state_labels{k});
end
sgtitle('States vs Time, NonLinear Dynamics Simulation')

%% End of code
toc
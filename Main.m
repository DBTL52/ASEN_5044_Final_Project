%% Decker Lazzeri 5044 Project Main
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
Rtrue = readmatrix("Data\Qtrue.csv");
tvec = readmatrix("Data\Qtrue.csv");
ydata = readmatrix("Data\Qtrue.csv");

% Save into structure
data = 

%% Linearize system
% Set Givens and Inital Conditions
r_0 = 6678;  mu = 398600;
X_0 = r_0;
Y_0 = 0;
dX_0 = 0;
dY_0 = r_0 * sqrt(mu/r_0);

% Make A Matrix
A21 = -( mu*(Y_0.^2 - 2*X_0.^2) ) / ( X_0.^2 + Y_0.^2 ).^(5/2);
A43 = -( mu*(X_0.^2 - 2*Y_0.^2) ) / ( X_0.^2 + Y_0.^2 ).^(5/2);

A23 = ( 3*mu*X_0*Y_0 ) / ( X_0.^2 + Y_0.^2 ).^(5/2);
A41 = ( 3*mu*X_0*Y_0 ) / ( X_0.^2 + Y_0.^2 ).^(5/2);

A = [0,1,0,0; A21,0,A23,0; 0,0,0,1; A41,0,A43,0];

% Make B Matrix
B = [0,0; 1,0; 0,0; 0,1];

% Make Gamma Matrix
Gamma = [0,0; 1,0; 0,0; 0,1];

% Tracking Stations
RE = 6378;  wE = 2*pi/86400;
theta_0 = @(I) (I-1) * pi/6;
X_i = @(t,I) RE*cos(wE*t + theta_0(I));
Y_i = @(t,I) RE*sin(wE*t + theta_0(I));

% Measurement Error Vector Elements
rho_i = @(X_t,X_i,t,I) sqrt( (X_t+X_i(t,I)).^2 + (Y_t+Y_i(t,I)).^2 );


%% End of code
toc
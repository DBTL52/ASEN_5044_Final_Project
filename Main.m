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
dX_i = @(t,I) -RE*wE*sin(wE*t + theta_0(I));
dY_i = @(t,I) RE*wE*cos(wE*t + theta_0(I));

% Measurement Error Vector Elements
rho_i = @(X_t,Y_t,t,I) sqrt( (X_t-X_i(t,I)).^2 + (Y_t-Y_i(t,I)).^2 );

% C Matrix (Assume station 1)
Xdiff = X_0-X_i(0,1);   dXdiff = dX_0 - dX_i(0,1);
Ydiff = Y_0-Y_i(0,1);   dYdiff = dY_0 - dY_i(0,1);
C11 = Xdiff/sqrt( Xdiff.^2 + Ydiff.^2 );
C13 = Ydiff/sqrt( Xdiff.^2 + Ydiff.^2 );

rho = rho_i(X_0,Y_0,0,1);
C21 = ( (rho.^2)*dXdiff - ( Xdiff*dXdiff + Ydiff*dYdiff )*Xdiff )/rho.^3;
C23 = ( (rho.^2)*dYdiff - ( Xdiff*dXdiff + Ydiff*dYdiff )*Ydiff )/rho.^3;
C22 = Xdiff/rho;
C24 = Ydiff/rho;

C31 = -Ydiff/rho.^2;
C33 = Xdiff/rho.^2;

C = [C11, 0, C13, 0; C21, C22, C23, C24; C31, 0, C33, 0];

% D Matrix
D = zeros(3,2);

% Find Linearized DT system
[F,G,H,M,Omega] = linearizeDTMatrices(A,B,C,D,Gamma,10);

%% End of code
toc
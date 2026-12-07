%% Run Monte Carlo Sim
% This is a .m script that runs the monte carlo simulation for some amount
% of runs and saves them into a structure.

%% Initialize
clc; clear; close all
tic
set(groot,'DefaultAxesYLimitMethod','padded')
set(groot,'DefaultAxesXLimitMethod','padded')

%% Struct Name Prompt
name = input("Name of Structure as a string (type N/A if you want this to be truth data): ");
if name == "N/A"
    name = "MCStruct";
    mult = 1;
elseif name == "stop"
    error("Halted MC iterations")
else
    mult = input("Enter the multiplier you would like on Qtrue: ");
end

%% User Booleans
% Add functions and data path
addpath("Functions")
addpath("Data")

%% Process and save data
whos -file Data\orbitdeterm_finalproj_KFdata.mat
load Data\orbitdeterm_finalproj_KFdata.mat

%% NEES and NIS Checks
% Set Givens and Inital Conditions
r_0 = 6678;  mu = 398600;
X_0 = r_0;
Y_0 = 0;
dX_0 = 0;
dY_0 = r_0 * sqrt(mu/r_0^3);
Delta_t = 10;

% Make time vector
time = 0:10:14000; % Time vector (s)

% Guessed P_0
P_0 = diag([0.1, 0.001, 0.1, 0.001].^2);

% Simualte Dynamics
dx0 = [0;0.075;0;-0.021];
[~,~,~,~,~,yla,~,~] = SimulateDynamics(X_0,Y_0,dX_0,dY_0,dx0,false);

% Get yk
yk = threeD2Cell(yla);

% - Generating MonteCarlo
clear MCStruct;
maxt = time(end);
N = 100; %Number of MonteCarlo iterations
Q = Qtrue .* mult;
for i = 1:N
    disp("MC Iteration " + i)
    x0 = chol(P_0,'lower')*randn([4,1]);
    x0_nom = [r_0;0;0;sqrt(mu/r_0)];
    [t,X,meas,vis] = MonteCarloSim(x0+x0_nom,maxt,Delta_t,Q,Rtrue,mu);
    %Saving Data in a Structure
    MCStruct.("it"+i).time = t;
    MCStruct.("it"+i).X = X;
    MCStruct.("it"+i).meas = meas;
    MCStruct.("it"+i).vis=vis;
    MCStruct.("it"+i).P_0=P_0;
end
save(name + ".mat",'MCStruct')

%% Plotting MC comparison
tsamp = [11,101,501,1201];
MCplots = figure();
for i = 1:length(tsamp)
samp = tsamp(i);
subplot(2,2,i)
rMC = zeros(N,1);
drMC = zeros(N,1);
for j = 1:N
    disp(j)
    if isempty(MCStruct.("it"+j).meas{samp}) == true
        rMC(j) = nan;
        drMC(j) = nan;
    else
        rMC(j) = MCStruct.("it"+j).meas{samp}(1); 
        drMC(j) = MCStruct.("it"+j).meas{samp}(2);
    end
end
rMC = rMC(~isnan(rMC));
drMC = drMC(~isnan(drMC));
scatter(rMC,drMC, 'filled', "MarkerFaceColor","b","MarkerEdgeColor","b", "DisplayName","MonteCarlo Iterations")
hold on
scatter(yk{samp}(1),yk{samp}(2), "filled", "square", "MarkerEdgeColor",'r',"MarkerFaceColor",'r',"DisplayName" , "Nominal Measurements")
hold off
grid minor
ylabel("$\delta \rho$ km/s",Interpreter="latex")
xlabel("$\rho$ km",Interpreter="latex")
title("$t=" + tvec(samp) + "$",Interpreter="latex")
end
sgtitle("Monte Carlo Comparisons at Varying $t$", Interpreter="latex")

%% End of code
toc
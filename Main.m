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
runMC = 0;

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
yk = threeD2Cell(yla);

% LKF
close all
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

%% LKF NEES and NIS Checks
% Generating MonteCarlo Simulations
N = 100; %Number of MonteCarlo iterations
if runMC == 1
maxt = time(end);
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
else
    load("MCStruct.mat")
end

%Plotting MC comparison
tsamp = [10,100,500,1200];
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
title("$t=" + samp + "$",Interpreter="latex")
end
sgtitle("Monte Carlo Comparisons at Varying $t$", Interpreter="latex")


%% - NIS -
a = 0.05;
type = "LKF";
[bounds,ebar3,ebar6] = NIS(MCStruct,perturb_x0,xnom,P_0,a,Qtrue,Rtrue,type,StatIDLA);

%% End of code
toc
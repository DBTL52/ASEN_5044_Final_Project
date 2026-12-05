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
runMC = 1;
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
[xla,xnl,dxla,dxnl,xnom,yla,ynl,~] = SimulateDynamics(X_0,Y_0,dX_0,dY_0);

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
plot(time,x_p(2,:))
hold on
plot(time,xnom(2,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$\dot{X}$",Interpreter="latex")

nexttile
plot(time,x_p(3,:))
hold on
plot(time,xnom(3,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$Y$",Interpreter="latex")

nexttile
plot(time,x_p(4,:))
hold on
plot(time,xnom(4,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$\dot{Y}$",Interpreter="latex")

xlabel("Time [s]")
title(tiles,"LKF Using Given Data")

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

%% NEES and NIS Checks
% - Generating MonteCarlo
clear MCStruct;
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

%% Local Functions
function v = nisval(e,S)
    if isempty(e) || any(isnan(e))
        v = NaN;
    else
        e(3:3:end) = wrapToPi(e(3:3:end));
        v = e'*(S\e);
    end
end
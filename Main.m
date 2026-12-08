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

% Preallocated plot names
state_labels = {'$X$ (km)','$\dot{X}$ (km/s)', '$Y$ (km)','$\dot{Y}$ (km/s)'};

% Add functions and data path
addpath("Functions")
addpath("Data")

%% Process and save data
whos -file Data\orbitdeterm_finalproj_KFdata.mat
load Data\orbitdeterm_finalproj_KFdata.mat

%% Part 1 - Deterministic System Analysis
% Question 1 - CT Jacobians and CT liniearized system
% Set Givens and Inital Conditions
r_0 = 6678;  mu = 398600;
X_0 = r_0;
Y_0 = 0;
dX_0 = 0;
dY_0 = r_0 * sqrt(mu/r_0^3);
x0 = [X_0;dX_0;Y_0;dY_0]; % inital state

% Get CT Matrices
[A,B,C,D,Gamma] = CTMatrices(X_0,Y_0,dX_0,dY_0,0,1);

% Question 2 - Liniarize around nominal point and convert to DT
% Find Linearized DT system
[F,G,H,M,Omega] = linearizeDTMatrices(X_0,Y_0,dX_0,dY_0,0,10,1);

% Question 3- Simulate DT System with no process or measurement noise; plot
% resultant state and measurements to validate Jacobians and system model
% Simulate Dynamics 
dx0 = [0;0.075;0;-0.021]; % same starting pertrubation as provided graphics for easier comparison
% dx0 = [0;0;0;0]; % sanity check perturbation gives nominal state 
[xla,xnl,dxla,dxnl,xnom,yla,ynl,~] = ...
    SimulateDynamics(X_0,Y_0,dX_0,dY_0,dx0,false);

%% Question 4 - Linearized KF
% Set Givens and Inital Conditions
r_0 = 6678;  mu = 398600;
X_0 = r_0;
Y_0 = 0;
dX_0 = 0;
dY_0 = r_0 * sqrt(mu/r_0^3);
Delta_t = 10;

% Run Test of inital LKF
LKFSimulatedTestPlots(X_0,Y_0,dX_0,dY_0,Delta_t,Qtrue,Rtrue)

% Load in Monte Carlo
load("MCStruct.mat")
sim = MCStruct.("it"+1);
obs = sim.meas;
nT  = numel(obs);

% Process Data
StatIDLA = nan(12,nT);
yk = cell(nT,1);
statNums = 1:12;                  % Station numbers 
for idx = 1:nT
    if isempty(obs{idx})
        % Save empty data
        StatIDLA(:,idx) = nan(12,1);
        yk{idx} = [];
    else
        % Get station id and sort
        satID = statNums(sim.vis{idx});
        % Save station data
        StatIDLA(satID,idx) = transpose(satID);
        % Save data as a column vector
        if ~iscolumn(obs{idx})
            yk{idx} = transpose(obs{idx});
        else
            yk{idx} = obs{idx};
        end
    end
end

% Guessed P_0
P_0 = diag([10^2, 0.1^2, 10^2, 0.1^2]);

% Call LKF
[dx_p,sigma,P_p_vec,K_cell,S_cell,e_cell,time] = ...
     LKF_fun(xnom,[0;0;0;0],yk,Delta_t,P_0,Qtrue,Rtrue,StatIDLA);

% Plot the LKF using Given Data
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

%% - NEES/NIS -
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
plotNIS_NEES(bounds,ebar3,ebar6,NEES_ebar,NEES_bounds,time,type,"$Q_{true}$")

%% Tuning
%Testing Smaller Q
QLKF = Qtrue .* 0.1;
load("MCStruct0p1.mat")
[bounds,ebar3,ebar6,NEES_ebar,NEES_bounds] = ...
    NIS_NEES(MCStruct,perturb_x0,xnom,P_0,a,QLKF,Rtrue,type);
plotNIS_NEES(bounds,ebar3,ebar6,NEES_ebar,NEES_bounds,time, type,"$0.1 \cdot Q$")

%% final plots of simulated data for LKF
% Process Data
SimData = MCStruct.it1.meas;
SimVis  = MCStruct.it1.vis;
SimRawState = reshape([MCStruct.it1.X{:}], 4, []);
nT  = numel(SimData);
StatIDLA = nan(12,nT);
yk = cell(nT,1);
statNums = 1:12;                  % Station numbers 
for idx = 1:nT
    if isempty(SimData{idx})
        % Save empty data
        StatIDLA(:,idx) = nan(12,1);
        yk{idx} = [];
    else
        % Get station id and sort
        satID = statNums(SimVis{idx});
        % Save station data
        StatIDLA(satID,idx) = transpose(satID);
        % Save data as a column vector
        if ~iscolumn(SimData{idx})
            yk{idx} = transpose(SimData{idx});
        else
            yk{idx} = SimData{idx};
        end
    end
end


% Call LKF
[dx_p,sigma,P_p_vec,K_cell,S_cell,e_cell,time] = ...
     LKF_fun(xnom,[0;0;0;0],yk,Delta_t,MCStruct.it1.P_0,QLKF,Rtrue,StatIDLA);

% Plot the LKF using Given Data
x_pLKF = xnom + dx_p;
upperLKF = x_pLKF + (2 * sigma);
lowerLKF = x_pLKF - (2 * sigma);

% Plot results 
figure(Name = "LKF-State_Q4-1")
t = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:4
    nexttile; hold on;
    p1 = plot(time, x_pLKF(k,:), 'b-');
    p2 = plot(time, upperLKF(k,:), 'k--');
    plot(time, lowerLKF(k,:), 'k--'); % Excluded from legend so 'k--' isn't listed twice
    p3 = plot(time, SimRawState(k,:), 'r:');
    grid on; xlim([time(1), time(end)]);
    ylabel(state_labels{k}, Interpreter="latex");
    if k == 4
        xlabel('Time (sec)');
    end
    hold off;
end
title(t, 'States vs Time, LKF - Simulated Data')
lgd = legend([p1, p2, p3], {'LKF Estimate', '± 2 Sigma Bounds', 'Nonlinear Dynamics'}, ...
    'Orientation', 'horizontal');
lgd.Layout.Tile = 'south';
figName = get(gcf, "Name");
saveas(gcf, fullfile(pwd, "Figures", figName + ".png"))
% Plot results 
figure(Name = "LKF-State_Q4-2")
t = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:4
    nexttile; hold on;
    p1 = plot(time, x_pLKF(k,:)-SimRawState(k,:), 'b-');
    grid on; xlim([time(1), time(end)]);
    ylabel(state_labels{k}, Interpreter="latex");
    if k == 4
        xlabel('Time (sec)');
    end
    hold off;
end
title(t, 'States vs Time, LKF - Simulated Data Comparison to Nonlinear')
figName = get(gcf, "Name");
saveas(gcf, fullfile(pwd, "Figures", figName + ".png"))
%% Question 5 - Extended KF
% Re-Process data 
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

%% - NEES/NIS -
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
type = "EKF";
perturb_x0 = zeros(4,1);

% Run NIS and NEES
[bounds,ebar3,ebar6,NEES_ebar,NEES_bounds] = ...
    NIS_NEES(MCStruct,perturb_x0,xnom,P_0,a,Qtrue,Rtrue,type);
% Plot
plotNIS_NEES(bounds,ebar3,ebar6,NEES_ebar,NEES_bounds,time,type,"$Q_{true}$")

%% Tuning
%Testing Much Larger Q
QEKF = Qtrue .* 1.1;
load("MCStruct0p1.mat")
[bounds,ebar3,ebar6,NEES_ebar,NEES_bounds] = ...
    NIS_NEES(MCStruct,perturb_x0,xnom,P_0,a,QEKF,Rtrue,type);
plotNIS_NEES(bounds,ebar3,ebar6,NEES_ebar,NEES_bounds,time, type,"$1.1 \cdot Q$")

%% final plots of simulated data for EKF
% Process Data
SimData = MCStruct.it1.meas;
SimVis  = MCStruct.it1.vis;
SimRawState = reshape([MCStruct.it1.X{:}], 4, []);
nT  = numel(SimData);
StatIDLA = nan(12,nT);
yk = cell(nT,1);
statNums = 1:12;                  % Station numbers 
for idx = 1:nT
    if isempty(SimData{idx})
        % Save empty data
        StatIDLA(:,idx) = nan(12,1);
        yk{idx} = [];
    else
        % Get station id and sort
        satID = statNums(SimVis{idx});
        % Save station data
        StatIDLA(satID,idx) = transpose(satID);
        % Save data as a column vector
        if ~iscolumn(SimData{idx})
            yk{idx} = transpose(SimData{idx});
        else
            yk{idx} = SimData{idx};
        end
    end
end

% Call EKF
[x_pEKF,sigma,P_p_vec,K_cell,S_cell,e_cell,time] = ...
     EKF_fun(x0,yk,Delta_t,MCStruct.it1.P_0,QLKF,Rtrue,StatIDLA);
upperEKF = x_pEKF + (2 * sigma);
lowerEKF = x_pEKF - (2 * sigma);

% Plot results 
figure(Name = "EKF-State_Q5-1")
t = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:4
    nexttile; hold on;
    p1 = plot(time, x_pEKF(k,:), 'b-');
    p2 = plot(time, upperEKF(k,:), 'k--');
    plot(time, lowerEKF(k,:), 'k--'); % Excluded from legend so 'k--' isn't listed twice
    p3 = plot(time, SimRawState(k,:), 'r:');
    grid on; xlim([time(1), time(end)]);
    ylabel(state_labels{k}, Interpreter="latex");
    if k == 4
        xlabel('Time (sec)');
    end
    hold off;
end
title(t, 'States vs Time, EKF - Simulated Data')
lgd = legend([p1, p2, p3], {'EKF Estimate', '± 2 Sigma Bounds', 'Nonlinear Dynamics'}, ...
    'Orientation', 'horizontal');
lgd.Layout.Tile = 'south';
figName = get(gcf, "Name");
saveas(gcf, fullfile(pwd, "Figures", figName + ".png"))
% Plot results 
figure(Name = "EKF-State_Q4-2")
t = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:4
    nexttile; hold on;
    p1 = plot(time, x_pEKF(k,:)-SimRawState(k,:), 'b-');
    grid on; xlim([time(1), time(end)]);
    ylabel(state_labels{k}, Interpreter="latex");
    if k == 4
        xlabel('Time (sec)');
    end
    hold off;
end
title(t, 'States vs Time, EKF - Simulated Data Comparison to Nonlinear')
figName = get(gcf, "Name");
saveas(gcf, fullfile(pwd, "Figures", figName + ".png"))

%% Question 6 - Implement LKF and EXF on provided measurements and compare
% Process data from provided data file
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

%-------------------------------------------------------------------------
% LKF 
[dx_p,sigma,P_p_vec,K_cell,S_cell,e_cell,time] = ...
     LKF_fun(xnom,[0;0;0;0],yk,Delta_t,P_0,QLKF,Rtrue,StatIDLA);

x_pLKF =xnom+dx_p;
upperLKF = x_pLKF + (2 * sigma);
lowerLKF = x_pLKF - (2 * sigma);

% Plot results 
figure(name = "LKF-State_Q6")
for k = 1:4
    subplot(4, 1, k); hold on;
    plot(time, x_pLKF(k,:), 'b-');
    plot(time, upperLKF(k,:), 'r--');
    plot(time, lowerLKF(k,:), 'r--');
    grid on; xlim([time(1), time(end)]);
    xlabel('Time (sec)'); ylabel(state_labels{k}, Interpreter="latex");
    hold off;
end
sgtitle('States vs Time, LKF - Observation Data Log')

% Save figure
figName = get(gcf,"Name");
saveas(gcf, pwd + "\Figures\" + figName + ".png")


% ------------------------------------------------------------------------
% EKF
[x_pEKF,sigma,P_p_vec,K_cell,S_cell,e_cell,time] = ...
     EKF_fun(x0,yk,Delta_t,P_0,QEKF,Rtrue,StatIDLA);

upperEKF = x_pEKF + (2 * sigma);
lowerEKF = x_pEKF - (2 * sigma);

% Plot results 
figure(name = "EKF-State_Q6")
for k = 1:4
    subplot(4, 1, k); hold on;
    plot(time, x_pEKF(k,:), 'b-');
    plot(time, upperEKF(k,:), 'r--');
    plot(time, lowerEKF(k,:), 'r--');
    grid on; xlim([time(1), time(end)]);
    xlabel('Time (sec)'); ylabel(state_labels{k}, Interpreter="latex");
    hold off;
end
sgtitle('States vs Time, EKF - Observation Data Log')

% Save figure
figName = get(gcf,"Name");
saveas(gcf, pwd + "\Figures\" + figName + ".png")

% ------------------------------------------------------------------------
% zoomed in comparison
figure(name = "Comp-State_Q6-1")
startt = 1;
endt = 11;
for k = 1:4
    subplot(4, 2, 2*k-1); hold on;
    plot(time(startt:endt), x_pLKF(k,startt:endt), 'b-');
    plot(time(startt:endt), upperLKF(k,startt:endt), 'r--');
    plot(time(startt:endt), lowerLKF(k,startt:endt), 'r--');
    grid on; xlim([time(startt), time(endt)]);
    xlabel('Time (sec)'); ylabel(state_labels{k}, Interpreter="latex");
    hold off;
    if k==1
        title("LKF")
    end
    
    subplot(4, 2, 2*k); hold on;
    plot(time(startt:endt), x_pEKF(k,startt:endt), 'b-');
    plot(time(startt:endt), upperEKF(k,startt:endt), 'r--');
    plot(time(startt:endt), lowerEKF(k,startt:endt), 'r--');
    grid on; xlim([time(startt), time(endt)]);
    xlabel('Time (sec)'); ylabel(state_labels{k}, Interpreter="latex");
    hold off;
    if k==1
        title("EKF")
    end
end
sgtitle('States vs Time, zoomed in Filter Comparison - Observation Data Log - 1')

% Save figure
figName = get(gcf,"Name");
saveas(gcf, pwd + "\Figures\" + figName + ".png")

figure(name = "Comp-State_Q6-2")
startt = 1100;
endt = 1300;
for k = 1:4
    subplot(4, 2, 2*k-1); hold on;
    plot(time(startt:endt), x_pLKF(k,startt:endt), 'b-');
    plot(time(startt:endt), upperLKF(k,startt:endt), 'r--');
    plot(time(startt:endt), lowerLKF(k,startt:endt), 'r--');
    grid on; xlim([time(startt), time(endt)]);
    xlabel('Time (sec)'); ylabel(state_labels{k}, Interpreter="latex");
    hold off;
    if k==1
        title("LKF")
    end
    
    subplot(4, 2, 2*k); hold on;
    plot(time(startt:endt), x_pEKF(k,startt:endt), 'b-');
    plot(time(startt:endt), upperEKF(k,startt:endt), 'r--');
    plot(time(startt:endt), lowerEKF(k,startt:endt), 'r--');
    grid on; xlim([time(startt), time(endt)]);
    xlabel('Time (sec)'); ylabel(state_labels{k}, Interpreter="latex");
    hold off;
    if k==1
        title("EKF")
    end
end
sgtitle('States vs Time, zoomed in Filter Comparison - Observation Data Log - 2')

% Save figure
figName = get(gcf,"Name");
saveas(gcf, pwd + "\Figures\" + figName + ".png")

%% End of code
toc
function [x,xnl,dx,dxnl,xnom,yla,ynl,VisStatIDLA] = ...
    SimulateDynamics(X,Y,dX,dY,dx0,showPlotBool)
% SimulateDynamics is a function that recreates a simulated set of states
% and measurements of a satellite viewed by 12 ground stations both as a
% nonlinear calculation and a linear approximation
%-----------------------inputs---------------------------------------------
%   [X;dX;Y;dY] - initial nominal state vector of the spacecraft 
%   dx0 - initial perturbation of nominal state vector of spac
%   showPlotBool - Boolean saying to show plots (true) or not (false)
%-----------------------outputs--------------------------------------------
%   below outputs are all simulated results:
%   x - (n x time) linear approximated total state over time
%   xnl - (n x time) nonlinear total state over time
%   dx - (n x time) linear approximated state perturbations
%   dxnl - (n x time) nonlinear perturbations
%   yla - (12 x time x m) linear approximation measurement data
%   ynl - (12 x time x m) nonlinear measurement data

% setup simulation
t = 0:10:14000; % Time vector (s)
mu = 398600;
dx = zeros(4, length(t)); % preallocate perturbation state vector
dx(:, 1) = dx0; % initalize perturbation (match provided 
% solution to compare)
u = zeros(2, length(t));

% Define nonlinear model as anonymous function with no process noise
xdot = @(x, u) [x(2);
-mu*x(1)/((x(1)^2)+x(3)^2)^1.5 + u(1);
x(4);
-mu*x(3)/((x(1)^2)+x(3)^2)^1.5 + u(2)];

% Define initial total state and with perturbation
xnom0 = [X,dX,Y,dY];
x0 = xnom0' + dx(:, 1);

% Define wrapper function for use in ODE45
xdotwrap = @(t, x) xdot(x, [0; 0]);
% Compute total state using ODE45
options = odeset('RelTol', 1e-12); % Set ODE45 options
[~, xnom] = ode45(xdotwrap, t, xnom0', options);
xnom = xnom'; % Take transpose so that dimensions mat
[~, xnl] = ode45(xdotwrap, t, x0, options);
xnl = xnl'; % Take transpose so that dimensions mat

% Compute perturbation states over time for linear approximation
for i = 2:length(t)
    [F,G,~,~,~] = linearizeDTMatrices(xnom(1,i-1), xnom(3,i-1), ...
                                   xnom(2,i-1), xnom(4,i-1), t(i-1), 10, 1);
    dx(:, i) = F*dx(:, i-1) + G*u(:, i-1);
end

% Compute total states over time for linear approximation
x = xnom + dx;

% Compute pert
dxnl = xnl - xnom;

% Compute simulated nonlinear measurement data
VisStatIDNL = NaN(12, length(t)); % nonlinear data sat visibility
rhoNL = NaN(12, length(t)); rhoDotNL = NaN(12, length(t));
phiNL = NaN(12, length(t));
for i = 1:length(t)
    [stationIDvec,rhoVec,rhoDotVec, phiVec] = statIDFun(xnl(:,i),t(i));
    VisStatIDNL(:,i) = stationIDvec; rhoNL(:,i) = rhoVec;
    rhoDotNL(:,i) = rhoDotVec; phiNL(:,i) = phiVec;
end
clear stationIDvec rhoVec rhoDotVec phiVec
ynl = cat(3,rhoNL,rhoDotNL,phiNL);


% Compute simulated linear approximation measurement data
VisStatIDLA = NaN(12, length(t)); % linear approx data sat visibility
dy = nan(12, length(t), 3); % preallocate perturbation data array
ynom = nan(12, length(t), 3); % preallocate nominal measurement array

for i = 1:length(t)
    % visibility against linearized total state
    %[VisStatIDLA(:,i), ~,~, ~] = statIDFun(x(:,i), t(i));
    % measurements from nominal state
    [VisStatIDLA(:,i), rhoN, rhoDotN, phiN] = statIDFun(xnom(:,i), t(i));
    for j = 1:12
        if VisStatIDLA(j,i)==j
            ynom(j,i,:) = [rhoN(j);rhoDotN(j);phiN(j)];
            [~,~,H,M,~] = linearizeDTMatrices(xnom(1,i), xnom(3,i), ...
                              xnom(2,i), xnom(4,i), t(i), 10, j);
            dy(j, i,:) = H*dx(:,i) + M*u(:,i);
        end
    end
    clear rhoN rhoDotN phiN
end
yla = ynom + dy;
% keep phi in [-pi, pi] prevent angle wrap
yla(:,:,3) = wrapToPi(yla(:,:,3));

% plot
if showPlotBool
    state_labels = {'X (km)','Xdot(km/s)', 'Y (km)','Ydot(km/s)'};
    Data_labels = ...
        {'rho^{i} (km)','rhodot^{i} (km/s)', '\phi^{i} (rad)',...
        'Visible Station ID'};
    Perturb_labels = ...
        {'\deltaX (km)','\deltaXdot(km/s)', '\deltaY (km)',...
        '\deltaYdot(km/s)'};
    
    % States vs Time Full Nonlinear Dynamics
    figure;
    idx = [1,136,402,726,1098,length(t)];
    for k = 1:4
        subplot(4, 1, k);
        p=plot(t, xnl(k,:), 'b-');
        grid on; xlim([t(1), t(end)]);
        xlabel('Time (sec)'); ylabel(state_labels{k});
        addDataTips(p,t,xnl(k,:),idx)
    end
    sgtitle('States vs Time, NonLinear Dynamics Simulation')
    
    % Full Nonlinear Model Data Simulation
    figure;
    subplot(4, 1, 1); hold on;
    for i = 1:12
        plot(t, ynl(i,:,1), '*');
    end
    grid on; xlim([t(1), t(end)]);
    xlabel('Time (sec)'); ylabel(Data_labels{1}); hold off;
    subplot(4, 1, 2); hold on;
    for i = 1:12
        plot(t, ynl(i,:,2), 'o');
    end
    grid on; xlim([t(1), t(end)]);
    xlabel('Time (sec)'); ylabel(Data_labels{2}); hold off;
    subplot(4, 1, 3); hold on;
    for i = 1:12
        plot(t, ynl(i,:,3), 'square');
    end
    grid on; xlim([t(1), t(end)]);
    xlabel('Time (sec)'); ylabel(Data_labels{3}); hold off;
    subplot(4, 1, 4); hold on;
    for i = 1:12
        plot(t, VisStatIDNL(i,:), '^');
    end
    grid on; xlim([t(1), t(end)]);
    xlabel('Time (sec)'); ylabel(Data_labels{4}); hold off;
    sgtitle('Full NonLinear Model Data Simulation (Measurements)')
    
    % States vs Time, Linearized Approximate Dynamics
    figure;
    idx = [1,285,657,963,length(t)];
    for k = 1:4
        subplot(4, 1, k);
        p=plot(t, x(k,:), 'b-');
        grid on; xlim([t(1), t(end)]);
        xlabel('Time (sec)'); ylabel(state_labels{k});
        addDataTips(p,t,x(k,:),idx)
    end
    sgtitle('States vs Time, Linear Approx. Dynamics Simulation')
    
    % Liniearized approx. perturbations vs Time
    figure;
    idx = [1,348,742,1107,length(t)];
    for k = 1:4
        subplot(4, 1, k);
        p=plot(t, dx(k,:), 'b-');
        grid on; xlim([t(1), t(end)]);
        xlabel('Time (sec)'); ylabel(Perturb_labels{k});
        addDataTips(p,t,dx(k,:),idx)
    end
    sgtitle('Linear Approx. Perturbations vs Time')
    
    % Approximate Linearized Model Data Simulation
    figure;
    subplot(4, 1, 1); hold on;
    for i = 1:12
        plot(t, yla(i,:,1), '*');
    end
    grid on; xlim([t(1), t(end)]);
    xlabel('Time (sec)'); ylabel(Data_labels{1}); hold off;
    subplot(4, 1, 2); hold on;
    for i = 1:12
        plot(t, yla(i,:,2), 'o');
    end
    grid on; xlim([t(1), t(end)]);
    xlabel('Time (sec)'); ylabel(Data_labels{2}); hold off;
    subplot(4, 1, 3); hold on;
    for i = 1:12
        plot(t, yla(i,:,3), 'square');
    end
    grid on; xlim([t(1), t(end)]);
    xlabel('Time (sec)'); ylabel(Data_labels{3}); hold off;
    subplot(4, 1, 4); hold on;
    for i = 1:12
        plot(t, VisStatIDLA(i,:), '^');
    end
    grid on; xlim([t(1), t(end)]);
    xlabel('Time (sec)'); ylabel(Data_labels{4}); hold off;
    sgtitle('Approximate Linearized Model Data Simulation (Measurements)')
end
end

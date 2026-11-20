function [x,xnl,dx,dxnl] = SimulateDynamics(X,Y,dX,dY)
% setup simulation
t = 0:10:14000; % Time vector (s)
mu = 398600;
dx = zeros(4, length(t)); % preallocate perturbation state vector
dx(:, 1) = [0,0.075,0,-0.021]; % initalize perturbation (match provided 
% solution to compare)
u = zeros(2, length(t));

% Define nonlinear model as anonymous function with no process noise
xdot = @(x, u) [x(2);
-mu*x(1)/((x(1)^2)+x(3)^2)^1.5 + u(1);
x(4);
-mu*x(3)/((x(1)^2)+x(3)^2)^1.5 + u(2)];

% Define initial total state and with perturbation
xnom0 = [X_0,dX_0,Y_0,dY_0];
x0 = xnom0' + dx(:, 1);

% Define wrapper function for use in ODE45
xdotwrap = @(t, x) xdot(x, [0; 0]);
% Compute total state using ODE45
options = odeset('RelTol', 1e-12); % Set ODE45 options
[toutnom, xnom] = ode45(xdotwrap, t, xnom0', options);
xnom = xnom'; % Take transpose so that dimensions mat
[toutnl, xnl] = ode45(xdotwrap, t, x0, options);
xnl = xnl'; % Take transpose so that dimensions mat

% Compute perturbation states over time
for i = 2:length(t)
    [F,G,H,M,Omega] = linearizeDTMatrices(xnom(1,i-1), xnom(3,i-1), ...
                                   xnom(2,i-1), xnom(4,i-1), t(i), 10, 1);
    dx(:, i) = F*dx(:, i - 1) + G*u(:, i);
end

% Compute total states over time
x = xnom + dx;
% Compute pert
dxnl = xnl - xnom;

% plot
state_labels = {'X (km)','Xdot(km/s)', 'Y (km)','Ydot(km/s)'};
Data_labels = {'rho^{i} (km)','rhodot^{i} (km/s)', '\phi^{i} (rad)','Visible Station ID'};
Perturb_labels = {'\deltaX (km)','\deltaXdot(km/s)', '\deltaY (km)','\deltaYdot(km/s)'};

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


end

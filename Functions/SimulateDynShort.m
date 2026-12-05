function [x,xnl,dx,dxnl,xnom,yla,ynl,VisStatIDLA] = SimulateDynShort(X,Y,dX,dY)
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
yla(:,:,3) = wrapToPi(yla(:,:,3));   % keep phi in [-pi, pi] prevent angle wrap
end


function [tsim, xsim, meassim, vissim] = MonteCarloSim(x0,tMax,dt,Q,R,mu)
%MonteCarloSim takes in the required data to conduct a series of monte
%carlo simulations in order to determine the NEES and NIS specifications
%for our system
%-----------------------inputs---------------------------------------------
%   x0 - double (4,1) - initial state
%   tMax - double - maximum time for simulation
%   dt - double - discrete time step
%   Q - double (4,4) - Q matrix (true data)
%   R - double (4,4) - R matrix (true data)
%-----------------------outputs--------------------------------------------
%   tsim - cell array - time steps of sims
%   xsim - cell array - state data of sims
%   meassim - cell array - measurment data of sims
%   vissim - cell array visibility of sims

%Creating discrete time vector
t_span = 0:dt:tMax;

%Cholesky Decompositions used for Noise
Sq = chol(Q, 'lower');
Sr = chol(R, 'lower');

%Initial Process Noise
u = Sq*randn([2,1]);
%u = zeros(2,1);

%Initial Position, to be updated throughout loop
X0 = x0;

%Pre-allocating cells prior to integration
tsim = cell(length(t_span), 1);     %preallocate cell arrays
xsim = cell(length(t_span), 1);
meassim = cell(length(t_span), 1);
vissim = cell(length(t_span), 1);
%set initial values
tsim{1} = 0;
xsim{1} = X0;

%Getting initial Visibility Measurements 
ids = statIDFun(X0,0);   ids = ids(~isnan(ids));
vis = false(1,12);   vis(ids) = true;
if isempty(ids)
    y = [];
else
    y = nomMeas(X0,0,ids); % [rho;rhodot;phi], station-major
    v = Sr*randn(3,numel(ids));
    %v = zeros(3,numel(ids));
    y = y + v(:);
    y(3:3:end) = wrapToPi(y(3:3:end));
end
meassim{1} = y;   vissim{1} = vis;

% Define nonlinear model as anonymous function with no process noise
xdot = @(x, u) [x(2);
-mu*x(1)/((x(1)^2)+x(3)^2)^1.5 + u(1);
x(4);
-mu*x(3)/((x(1)^2)+x(3)^2)^1.5 + u(2)];

%Loop over full time
opts = odeset('RelTol', 1e-12); % Set ODE45 options
for i = 2:length(t_span)
    % ODE 45 call
    [~,xnl] = ode45(@(t,x) xdot(x,u),[t_span(i-1) t_span(i)],X0,opts);

    % Pull out the end state
    xEnd = xnl(end,:)';

    % Save relavant data
    tsim{i} = t_span(i);   
    xsim{i} = xEnd;

    % Make measurements
    ids = statIDFun(xEnd,t_span(i));   
    ids = ids(~isnan(ids));
    vis = false(1,12);   
    vis(ids) = true;

    % If no stations are visible
    if isempty(ids)
        y = [];
    else
        y = nomMeas(xEnd,t_span(i),ids); % [rho;rhodot;phi], station-major
        v = Sr*randn(3,numel(ids));
        y = y + v(:);
        y(3:3:end) = wrapToPi(y(3:3:end));
    end

    % Save measurements
    meassim{i} = y;   
    vissim{i} = vis;

    u  = Sq*randn(2,1);
    X0 = xEnd;
end

end


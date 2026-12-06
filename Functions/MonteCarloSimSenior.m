function [tsim, xsim, meassim, vissim] = MonteCarloSimSenior(x0,tMax,dt,Q,R,mu)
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
[visBool,elRdR] = visMeasure(0,X0');
stats = sum(visBool);
vissim{1}=logical(visBool);

%Adding in Noise
if stats == 0
    y = [];
else
    y = elRdR(:,logical(visBool));
        for j = 1:stats
            v = Sr*randn([3,1]);
            y(:,j) = y(:,j) + v;
        end
end
meassim{1} = y;

%Loop over full time
opts = odeset('RelTol', 1e-12); % Set ODE45 options
for i = 2:length(t_span)
    % Define nonlinear model as anonymous function with no process noise
    xdot = @(x, u) [x(2);
    -mu*x(1)/((x(1)^2)+x(3)^2)^1.5 + u(1);
    x(4);
    -mu*x(3)/((x(1)^2)+x(3)^2)^1.5 + u(2)];

    %Integrate satellite for only 1 dt
    xdotwrap = @(t, x) xdot(x, u);
    [t,xnl] = ode45(xdotwrap,[t_span(i-1),t_span(i)],X0,opts);
    tsim{i} = t(end);
    xsim{i} = xnl(end,:)';
    % Compute simulated nonlinear measurement data
    VisStatIDNL = NaN(12, length(t)); % nonlinear data sat visibility
    rhoNL = NaN(12, length(t)); rhoDotNL = NaN(12, length(t));
    phiNL = NaN(12, length(t));
    for j = 1:length(t)
        [stationIDvec,rhoVec,rhoDotVec, phiVec] = statIDFun(xnl(j,:),t(j));
        VisStatIDNL(:,j) = stationIDvec; rhoNL(:,j) = rhoVec;
        rhoDotNL(:,j) = rhoDotVec; phiNL(:,j) = phiVec;
    end
%     if i == 100
%         disp("HELP")
%     end
    clear stationIDvec rhoVec rhoDotVec phiVec
    vissi = VisStatIDNL(:,1);
    vissi(isnan(vissi)) = 0;
    vissi(vissi ~= 0) = 1;
    if sum(vissi) == 1
        ynl = [mean(rhoNL(~isnan(rhoNL))), mean(rhoDotNL(~isnan(rhoDotNL))), mean(phiNL(~isnan(phiNL)))];
    elseif sum(vissi) == 2
        cleanRho = rhoNL(~isnan(rhoNL));
        cleanRhodot = rhoDotNL(~isnan(rhoDotNL));
        cleanPhi = phiNL(~isnan(phiNL));
        ynl = [mean(cleanRho(1,:)), mean(cleanRhodot(1,:)),mean(cleanPhi(1,:)),...
            mean(cleanRho(2,:)), mean(cleanRhodot(2,:)),mean(cleanPhi(2,:))];
    elseif sum(vissi) == 0
        ynl = [];
    elseif sum(vissi) == 3
        indvec = 1:12;
        rem1 = min(indvec(vissi ~= 0));
        rem2 =  max(indvec(vissi ~= 0));
        vissi(rem1) = 0; vissi(rem2) = 0;
        ynl =  [mean(rhoNL(~isnan(rhoNL))), mean(rhoDotNL(~isnan(rhoDotNL))), mean(phiNL(~isnan(phiNL)))];
    end
    meassim{i} = ynl;
    vissim{i} = logical(vissi)';

    %Update for next iteration
    u = Sq*randn([2,1]);
    X0 = xnl(end,:)';
end

end


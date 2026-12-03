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
opts = odeset('RelTol',2.22045e-14,'AbsTol',2.22045e-14);
for i = 2:length(t_span)
    %Integrate satellite for only 1 dt
    [tvec,Xmat] = ode113(@(t,X)EOMFun(t,X,u,mu),[t_span(i-1),t_span(i)],X0,opts);
    tsim{i} = tvec(end);
    xsim{i} = Xmat(end,:)';
    %Obtain Measurements
    [visBool,elRdR] = visMeasure(tvec(end),Xmat(end,:));
    stats = sum(visBool);
    vissim{i}=logical(visBool);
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
    meassim{i} = y;

    %Update for next iteration
    u = Sq*randn([2,1]);
    X0 = Xmat(end,:)';
end

end


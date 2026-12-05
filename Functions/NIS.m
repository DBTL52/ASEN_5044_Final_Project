function [bounds,ebar3,ebar6] = NIS(MCStruct,perturb_x0,xnom,P_0,a,Q,R,type,StatIDLA)
%NIS Summary of this function goes here
%   Detailed explanation goes here

%% Deteriming which Filter
if matches(type,"LKF")
    KF = @LKF_fun;
elseif matches(type, "EKF")
    KF = @EKF_fun;
else
    error("Must supply type name")
end

%% Testing Values
N = numel(fieldnames(MCStruct));
t_vec = cell2mat(MCStruct.it1.time);
dt = t_vec(2)-t_vec(1);
kTot = numel(t_vec)-1;

%% NIS Filter Estimate
% Pre-allocation
epsMat = nan(N,kTot);             % NIS value per run, per step
mMat   = nan(N,kTot);             % measurement dimension per run, per step
% Collect Data from each simulation
for i = 1:N
    sim = MCStruct.("it"+i);
    obs = sim.meas;
    nT  = numel(obs);
    yk = cell(nT,1);  StatIDMC = nan(12,nT);
    for k = 2:nT                      % skip k=0 like Main
        if ~isempty(obs{k})
            ids = find(sim.vis{k});   % ascending station IDs
            StatIDMC(ids,k) = ids;
            yk{k} = obs{k}(:);        % stack all visible stations
        end
    end
    %Inputting into KF
    [~,~,~,~,S_k,e_y,~] = KF(xnom,perturb_x0,yk,dt,P_0,Q,R,StatIDLA);

    %Finding epsilons
    for j = 1:numel(e_y)
        e = e_y{j};
        S = S_k{j};
        if isempty(e) || any(isnan(e))
            continue              % no valid measurement at this step
        end
        epsMat(i,j) = e' * (S \ e);   % e' * inv(S) * e
        mMat(i,j)   = numel(e);
    end
end

%% Averaging Runs
all3 = all(mMat == 3,1);
all6 = all(mMat == 6,1);
ebar3 = mean(epsMat,1);
ebar6 = mean(epsMat,1);
%Clearing invalid points
ebar3(~all3) = NaN;
ebar6(~all6) = NaN;

%Chi-square bounds
bounds = zeros(2,2);
for r = 1:2
    m = 3*r;
    bounds(r,:) = [chi2inv(a/2,   N*m),chi2inv(1-a/2, N*m)] / N;
end

end

 
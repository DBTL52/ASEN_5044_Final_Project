function [bounds,ebar3,ebar6] = NIS(MCStruct,perturb_x0,xnom,P_0,a,Q,R,type,~)
%NIS Monte Carlo average Normalized Innovation Squared (NIS) test.
%-----------------------inputs---------------------------------------------
%   MCStruct   - struct - Monte Carlo runs (fields it1..itN with .time,
%                .X, .meas, .vis)
%   perturb_x0 - (4,1)  - initial filter perturbation (use zeros(4,1))
%   xnom       - (4,k)  - nominal trajectory
%   P_0        - (4,4)  - initial covariance
%   a          - double - significance level (e.g. 0.05)
%   Q, R       - filter noise matrices
%   type       - string - "LKF" or "EKF"
%   (last input, StatIDLA, is ignored: visibility comes from each MC run)
%-----------------------outputs--------------------------------------------
%   bounds - (2,nT,2) - chi-square bounds per step, [lower;upper].
%            bounds(:,:,1) is for 3-dim innovations (1 station visible),
%            bounds(:,:,2) is for 6-dim innovations (2 stations visible).
%   ebar3  - (1,nT)   - mean NIS over runs with 3-dim innovations
%   ebar6  - (1,nT)   - mean NIS over runs with 6-dim innovations
%   Steps with no matching runs are NaN.

%% Determining which filter
if matches(type,"LKF")
    KF = @LKF_fun;
elseif matches(type,"EKF")
    KF = @EKF_fun;
else
    error("Must supply type name")
end

if isempty(perturb_x0)
    perturb_x0 = zeros(4,1);
end

%% Testing values
N     = numel(fieldnames(MCStruct));
t_vec = cell2mat(MCStruct.it1.time);
dt    = t_vec(2) - t_vec(1);
nT    = numel(t_vec);

%% NIS per run, per step
epsMat = nan(N,nT);     % NIS value
mMat   = nan(N,nT);     % measurement dimension
for i = 1:N
    sim = MCStruct.("it"+i);
    obs = sim.meas;

    % Build this run's measurements and station IDs (skip k=1 like Main)
    yk       = cell(nT,1);
    StatIDMC = nan(12,nT);
    for k = 2:nT
        if ~isempty(obs{k})
            ids = find(sim.vis{k});      % ascending station IDs
            StatIDMC(ids,k) = ids;
            yk{k} = obs{k}(:);           % stack all visible stations
        end                              % else stays [] / all NaN
    end

    % Run the filter with THIS run's visibility
    [~,~,~,~,S_k,e_y,~] = KF(xnom,perturb_x0,yk,dt,P_0,Q,R,StatIDMC);

    for j = 2:numel(e_y)
        e = e_y{j};
        S = S_k{j};
        if isempty(e) || any(isnan(e))
            continue
        end
        e(3:3:end) = wrapToPi(e(3:3:end));   % wrap bearing innovation
        epsMat(i,j) = e' * (S \ e);
        mMat(i,j)   = numel(e);
    end
end

%% Average over only the runs with matching measurement size
bounds = nan(2,nT,2);
ebar   = nan(2,nT);
for r = 1:2
    m    = 3*r;
    mask = (mMat == m);
    n    = sum(mask,1);                              % runs per step
    tot  = sum(epsMat .* mask, 1, 'omitnan');
    ok   = n > 0;
    ebar(r,ok) = tot(ok) ./ n(ok);
    for k = find(ok)
        bounds(:,k,r) = [chi2inv(a/2,   n(k)*m); ...
                         chi2inv(1-a/2, n(k)*m)] / n(k);
    end
end
ebar3 = ebar(1,:);
ebar6 = ebar(2,:);

end

function [bounds,ebar3,ebar6,NEES_ebar,NEES_bounds] = ...
    NIS_NEES(MCStruct,perturb_x0,xnom,P_0,a,Q,R,type)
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
kTot = numel(t_vec);

%% NIS/NEES Filter Estimate
% Pre-allocation
epsMat = nan(N,kTot);             % NIS value per run, per step
NEES_epsMat = nan(N,kTot);        % NEES value per run, per step
mMat   = nan(N,kTot);             % measurement dimension per run, per step
statNums = 1:12;                  % Station numbers 
% Collect Data from each simulation
for i = 1:N
    sim = MCStruct.("it"+i);
    obs = sim.meas;
    nT  = numel(obs);
    % Process data for LKF
    StatIDLA = nan(12,nT);
    yk = cell(nT,1);
    stateTrue = nan(4,nT);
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
        % Get true state
        stateTrue(:,idx) = sim.X{idx};
    end
    %Inputting into KF
    if type == "LKF"
        [x_p,~,P_vec,~,S_k,e_y,~] = KF(xnom,perturb_x0,yk,dt,P_0,Q,R,StatIDLA);
    elseif type == "EKF"
        [x_p,~,P_vec,~,S_k,e_y,~] = KF(xnom(:,1),yk,dt,P_0,Q,R,StatIDLA);
    end

    % Get epsilon x
    if matches(type,"LKF")
        x_p = xnom + x_p;
        e_x_tot = stateTrue - x_p;
    elseif matches(type, "EKF")
        e_x_tot = stateTrue - x_p;
    end

    %Finding epsilons
    for j = 1:numel(e_y)
        %NEES
        e_x = e_x_tot(:,j);
        P = reshape(P_vec(:,j),4,4);
        NEES_epsMat(i,j) = transpose(e_x) * (P \ e_x);

        % NIS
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
% NEES
NEES_ebar = mean(NEES_epsMat,1,'omitnan');

% Chi-square bounds
NEES_bounds = [chi2inv(a/2,   N*4),chi2inv(1-a/2, N*4)] ./ N;

% NIS
clear3 = epsMat;
clear3(mMat ~= 3) = nan;
clear6 = epsMat;
clear6(mMat ~= 6) = nan;
ebar3 = mean(clear3,1,'omitnan');
ebar6 = mean(clear6,1,'omitnan');

% Chi-square bounds
nRuns3 = sum(mMat==3,1);   % runs with ONE station visible at each step
nRuns6 = sum(mMat==6,1);   % runs with TWO stations visible at each step

lo3 = chi2inv(a/2,   3*nRuns3) ./ nRuns3;
hi3 = chi2inv(1-a/2, 3*nRuns3) ./ nRuns3;
lo6 = chi2inv(a/2,   6*nRuns6) ./ nRuns6;
hi6 = chi2inv(1-a/2, 6*nRuns6) ./ nRuns6;

bounds = [lo3;hi3;lo6;hi6];
% bounds = zeros(2,2);
% for r = 1:2
%     m = 3*r;
%     bounds(r,:) = [chi2inv(a/2,   N*m),chi2inv(1-a/2, N*m)] ./ N;
% end

end

 
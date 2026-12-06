function [x_p,sigma,P_p_vec,K_cell, S_cell, e_cell,time] = ...
    EKF_fun(x_0,yk,Delta_t,P_0,Q,R,StatIDs)
% EKF_fun is an extended kalman filter used for 5044 Final Project.
%-----------------------inputs---------------------------------------------
%   x_0 - (4,1) - initial guess of total state following [x;dx;y;dy] where 
%       (x,y) are the positions and (dx,dy) are their respective velocities.
%   yk - (m,k) - k time m measurements of the spacecraft.
%   Delta_t - double - time difference for every k
%   P_0 - (4,4) - inital covariance matrix
%   Q - (2,2) - The Q matrix
%   R - (3,3) - The R Matrix
%-----------------------outputs--------------------------------------------
%   x_p - (4,n) - esimated positions of the spaceraft
%   sigma - (4,n) - 1 Sigma standard deviation of each position
%   P_p_vec - (16,n) - the covariance matrix in vectorized form
%   K_vec - (16,n) - The K matrix in vectorized form
%   time - (1,k) - time vector

    % Make time vector
    time = (0:(size(yk,1)-1)) .* Delta_t;
    mu = 398600;

    % Preallocations
    x_p = nan(size(x_0,1),length(time));
    sigma = nan(size(x_0,1),length(time));
    P_p_vec = nan(size(P_0(:),1),length(time));
    K_cell = cell(length(time),1);
    S_cell = cell(length(time),1);
    e_cell = cell(length(time),1);

    % step 1: Initialization start with some initial guess of total state
    % and covariance
    x0 = x_0;
    P0 = P_0;
    x_p(:,1) = x_0;
    P_p_vec(:,1) = P_0(:);
    sigma(:,1) = sqrt(diag(P_0));
    K_cell{1} = []; S_cell{1} = []; e_cell{1} = [];

    % step 2: set k=0
    xk = x0;
    Pk = P0;

    % set up dynamic functions
    xdot = @(x, u) [x(2);
        -mu*x(1)/((x(1)^2)+x(3)^2)^1.5 + u(1);
        x(4);
        -mu*x(3)/((x(1)^2)+x(3)^2)^1.5 + u(2)];
    xdotwrap = @(t, x) xdot(x, [0; 0]);
    options = odeset('RelTol', 1e-12); % Set ODE45 options

    % step 5: recursion to step 3 for each time step (represented by for
    % loop)
    for k = 2:length(time)
        % Get satellite visibiliy
        ids = StatIDs(~isnan(StatIDs(:,k)),k);

        % step 3: Time update/prediction step for time k+1
        [~, xout] = ode45(xdotwrap, [time(k-1) time(k)], xk, options);
        xkp1_minus = xout(end,:)';
        [F,~,~,~,Omega] = linearizeDTMatrices(xk(1), xk(3), ...
                                   xk(2), xk(4), time(k), Delta_t, ids);
        Pkp1_minus = F*Pk*F' + Omega*Q*Omega';
        
        % Check if yk is empty
        if isempty(yk{k})
            xkp1_plus = xkp1_minus;
            Pkp1_plus = Pkp1_minus;
            K_cell{k} = [];
            S_cell{k} = [];
            e_cell{k} = [];
        else
            % step 4: Measurement update/correction step for time k+1
            [~,rhoVec,rhoDotVec, phiVec] = statIDFun(xkp1_minus,time(k));
            ytemp = [rhoVec(ids)'; rhoDotVec(ids)'; phiVec(ids)'];
            ykp_minus = ytemp(:); % equivalent to h
            [~,~,Hkp1,~,~] = linearizeDTMatrices(xkp1_minus(1), xkp1_minus(3), ...
                               xkp1_minus(2), xkp1_minus(4), time(k-1), Delta_t, ids);
            %disp("actual="+yk{k})
            %disp("predicted"+ykp_minus)
            assert(numel(ykp_minus) == numel(yk{k}), "size mismatch at k=%d", k)
            innov_kp1 = yk{k} - ykp_minus;
            innov_kp1(3:3:end) = wrapToPi(innov_kp1(3:3:end)); % mitigate angle wrap
            
            % Reformat R to fit Y
            Rf = kron(eye(numel(ids)),R);

            Kkp1 = Pkp1_minus*Hkp1'*inv(Hkp1*Pkp1_minus*Hkp1'+Rf);
            xkp1_plus = xkp1_minus+Kkp1*innov_kp1;
            Pkp1_plus = (eye(size(Pk,1))-Kkp1*Hkp1)*Pkp1_minus;
            
            % Relavent data save
            K_cell{k} = Kkp1;
            S_cell{k} = Hkp1*Pkp1_minus*transpose(Hkp1)+Rf;
            e_cell{k} = innov_kp1;
            %disp(k)
        end


        %%store results and cycle for next iteration
        xk = xkp1_plus';
        x_p(:,k) = xkp1_plus;
        Pk = Pkp1_plus;
        P_p_vec(:,k)=Pkp1_plus(:);
        sigma(:,k) = sqrt(diag(Pkp1_plus));
    end
end
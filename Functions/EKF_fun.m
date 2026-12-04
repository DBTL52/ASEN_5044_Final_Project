function [x_p,sigma,P_p_vec,K_vec,time] = ...
    EKF_fun(x_0,yk,Delta_t,P_0,Q,R)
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
    time = (0:(length(yk,2))) .* Delta_t;

    % step 1: Initialization start with some initial guess of total state
    % and covariance
    x0 = x_0;
    P0 = P_0;

    % step 2: set k=0
    xk = x0;
    Pk = P0;

    % also preallocate a way to save history and set up dynamic functions
    xk_filt_hist = zeros(length(xk),length(time)-1);
    Pk_filt_hist = zeros(size(Pk,1),size(Pk,2),length(time)-1);
    xdot = @(x, u) [x(2);
        -mu*x(1)/((x(1)^2)+x(3)^2)^1.5 + u(1);
        x(4);
        -mu*x(3)/((x(1)^2)+x(3)^2)^1.5 + u(2)];
    xdotwrap = @(t, x) xdot(x, [0; 0]);
    options = odeset('RelTol', 1e-12); % Set ODE45 options

    % step 5: recursion to step 3 for each time step (represented by for
    % loop)
    for k = 1:length(time)-1
        % step 3: Time update/prediction step for time k+1
        [~, xout] = ode45(xdotwrap, [time(k) time(k+1)], xk, options);
        xkp1_minus = xout(end,:)';
        [F,~,~,~,Omega] = linearizeDTMatrices(xk(1), xk(3), ...
                                   xk(2), xk(4), time(k), Delta_t, 1);
        Pkp1_minus = F*Pk*F' + Omega*Q*Omega';
        
        % step 4: Measurement update/correction step for time k+1
        [stationIDvec,rhoVec,rhoDotVec, phiVec] = statIDFun2(xk,time(k));
        ykp_minus = [rhoVec; rhoDotVec, phiVec]; % equivalent to h
        [~,~,Hkp1,~,~] = linearizeDTMatrices(xkp1_minus(1), xkp1_minus(3), ...
                           xkp1_minus(2), xkp1_minus(4), time(k), Delta_t, 1);
        innov_kp1 = yk(k) - ykp_minus;
        Kkp1 = Pkp1_minus*Hkp1'*inv(Hkp1*Pkp1_minus*Hkp1'+R);
        xkp1_plus = xkp1_minus+Kkp1*innov_kp1;
        Pkp1_plus = (eye(size(Pk,1))-Kkp1*Hkp1)*Pkp1_minus;

        %%store results and cycle for next iteration
        xk = xkp1_plus';
        xk_filt_hist(:,k) = mkp1_plus;
        Pk = Pkp1_plus;
        Pk_filt_hist(:,:,k)=Pkp1_plus;
    end

end
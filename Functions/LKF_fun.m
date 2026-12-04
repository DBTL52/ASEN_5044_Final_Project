function [x_p,sigma,P_p_vec,K_vec,time] = ...
    LKF_fun(x_norm,delta_x,yk,Delta_t,P_0,Q,R)
%LKF_fun is a linearized kalman filter used for 5044 Final Project.
%-----------------------inputs---------------------------------------------
%   x_norm - (4,1) - nominal state following [x;dx;y;dy] where (x,y) are
%       the positions and (dx,dy) are their respective velocities.
%   delta_x - (4,1) - perturbation from nominal state vector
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

    % Get positions
    X_norm = x_norm(1);
    Y_norm = x_norm(2);
    dX_norm = x_norm(3);
    dY_norm = x_norm(4);

    % Make time vector
    time = (0:(size(yk,1))) .* Delta_t;

    % Get time zero matrices
    statIDvec = statIDFun(x_norm,0);
    [Fk,~,~,~,Omega] = ...
    linearizeDTMatrices(X_norm,Y_norm,dX_norm,dY_norm,0,Delta_t,...
    statIDvec(~isnan(statIDvec)));
    statIDvec = statIDFun(x_norm,Delta_t);
    [~,~,Hkp1,~,~] = ...
    linearizeDTMatrices(X_norm,Y_norm,dX_norm,dY_norm,Delta_t,Delta_t,...
    statIDvec(~isnan(statIDvec)));

    % First iteration of KF Prediction
    x_m_1 = Fk*x_norm;
    P_m_1 = Fk*P_0*transpose(Fk) + Omega * Q * transpose(Omega);
    K_1 = P_m_1 * transpose(Hkp1)*inv(Hkp1*P_m_1*transpose(Hkp1)+R);
    
    % First iteration of KF Correction
    x_p_1 = x_m_1 + K_1*(yk{2}-Hkp1*x_m_1);
    P_p_1 = (eye(size(x_norm,1))-K_1*Hkp1)*P_m_1;
    
    % Preallocations
    kTot = size(time,2)-1;
    x_p = nan(size(x_norm,1),kTot);
    sigma = nan(size(x_norm,1),kTot);
    P_p_vec = nan(size(P_m_1(:),1),kTot);
    K_vec = nan(size(K_1(:),1),kTot);
    
    % Add in first iteration
    x_p(:,1) = x_p_1;
    sigma(:,1) = sqrt(diag(P_p_1));
    P_p_vec(:,1) = P_m_1(:);
    K_vec(:,1) = K_1(:);
    
    % Filter
    for k = 2:kTot
        % Get positions
        X = x_p_1(1);
        Y = x_p_1(2);
        dX = x_p_1(3);
        dY = x_p_1(4);

        % Get current time
        t = time(k);

        % Get time zero matrices
        statIDvec = statIDFun(X,Y,t);
        [Fk,~,~,~,Omega] = ...
        linearizeDTMatrices(X,Y,dX,dY,t,Delta_t,statIDvec);
        statIDvec = statIDFun(X,Y,t+Delta_t);
        [~,~,Hkp1,~,~] = ...
        linearizeDTMatrices(X,Y,dX,dY,t+Delta_t,Delta_t,statIDvec);

        % KF Prediction
        x_m_1 = Fk*x_p_1;
        P_m_1 = Fk*P_p_1*transpose(Fk) + Omega * Q * transpose(Omega);
        K_1 = P_m_1 * transpose(Hkp1)*inv(Hkp1*P_m_1*transpose(Hkp1)+R);
        
        % KF Correction
        x_p_1 = x_m_1 + K_1*(yk{k}-Hkp1*x_m_1);
        P_p_1 = (eye(size(x_norm,1))-K_1*Hkp1)*P_m_1;
    
        % Data Save
        x_p(:,k) = x_p_1;
        sigma(:,k) = sqrt(diag(P_p_1));
        P_p_vec(:,k) = P_m_1(:);
        K_vec(:,k) = K_1(:);
    end
end
function [dx_p,sigma,P_p_vec,K_vec,time] = ...
    LKF_fun(x_norm,delta_x,yk,Delta_t,P_0,Q,R,StatIDLA)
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

    % Get nominal Measurement
    [~,rhoVec,rhoDotVec, phiVec] = statIDFun(x_norm,0);
    y_norm = [rhoVec(~isnan(rhoVec));rhoDotVec(~isnan(rhoDotVec));...
        phiVec(~isnan(phiVec))];

    % Make time vector
    time = (0:(size(yk,1)-1)) .* Delta_t;

    % Get time zero matrices
    [Fk,~,~,~,Omega] = ...
    linearizeDTMatrices(X_norm,Y_norm,dX_norm,dY_norm,0,Delta_t,...
    StatIDLA(~isnan(StatIDLA(:,1)),1));
    [~,~,Hkp1,~,~] = ...
    linearizeDTMatrices(X_norm,Y_norm,dX_norm,dY_norm,Delta_t,Delta_t,...
    StatIDLA(~isnan(StatIDLA(:,2)),2));

    % First iteration of KF Prediction
    dx_m_1 = Fk*delta_x;
    P_m_1 = Fk*P_0*transpose(Fk) + Omega * Q * transpose(Omega);
    K_1 = P_m_1 * transpose(Hkp1)*inv(Hkp1*P_m_1*transpose(Hkp1)+R);
    
    % First iteration of KF Correction
    dx_p_1 = dx_m_1 + K_1*((yk{1}-y_norm)-Hkp1*dx_m_1);
    P_p_1 = (eye(size(delta_x,1))-K_1*Hkp1)*P_m_1;
    
    % Preallocations
    kTot = size(time,2)-1;
    dx_p = nan(size(delta_x,1),kTot);
    sigma = nan(size(delta_x,1),kTot);
    P_p_vec = nan(size(P_m_1(:),1),kTot);
    K_vec = cell(kTot,1);
    
    % Add in first iteration
    dx_p(:,1) = dx_p_1;
    sigma(:,1) = sqrt(diag(P_p_1));
    P_p_vec(:,1) = P_m_1(:);
    K_vec{1} = K_1(:);
    
    % Filter
    for k = 2:kTot
        % Get current time
        t = time(k);

        % Get current diplacement measurement
        A = ones(length(yk{k+1}) / 3,1);
        B = kron(A,y_norm);
        delta_y = yk{k+1}-B;

        % Get time matrices
        [Fk,~,~,~,Omega] = ...
        linearizeDTMatrices(X_norm,Y_norm,dX_norm,dY_norm,t,Delta_t,...
        StatIDLA(~isnan(StatIDLA(:,k)),k));
        [~,~,Hkp1,~,~] = ...
        linearizeDTMatrices(X_norm,Y_norm,dX_norm,dY_norm,t+Delta_t,Delta_t,...
        StatIDLA(~isnan(StatIDLA(:,k+1)),k+1));

        % KF Prediction
        dx_m_1 = Fk*dx_p_1;
        P_m_1 = Fk*P_p_1*transpose(Fk) + Omega * Q * transpose(Omega);

        % Reformat R to fit Y
        R_full = [];
        for i = 1:length(delta_y) / 3
            R_full = blkdiag(R_full, R);
        end

        % Calc K
        K_1 = P_m_1 * transpose(Hkp1)*inv(Hkp1*P_m_1*transpose(Hkp1)+R_full);
        
        % KF Correction
        dx_p_1 = dx_m_1 + K_1*(delta_y-Hkp1*dx_m_1);
        P_p_1 = (eye(size(x_norm,1))-K_1*Hkp1)*P_m_1;
    
        % Data Save
        dx_p(:,k) = dx_p_1;
        sigma(:,k) = sqrt(diag(P_p_1));
        P_p_vec(:,k) = P_m_1(:);
        if k == 21
            disp("HELP")
        end
        K_vec{k} = K_1(:);
    end
end
function [x_p,sigma,P_p_vec,K_vec] = LKF_fun(x_norm,yk,Delta_t,P_0,Q,R)

    % Get positions
    X_norm = x_norm(1);
    Y_norm = x_norm(2);
    dX_norm = x_norm(3);
    dY_norm = x_norm(4);

    % Get time zero matrices
    statIDvec = statIDFun(X_norm,Y_norm,0);
    [Fk,~,~,~,Omega] = ...
    linearizeDTMatrices(X_norm,Y_norm,dX_norm,dY_norm,0,Delta_t,statIDvec);
    [~,~,Hkp1,~,~] = ...
    linearizeDTMatrices(X_norm,Y_norm,dX_norm,dY_norm,Delta_t,Delta_t,statIDvec);

    % First itteration of KF Prediction
    x_m_1 = Fk*x_norm;
    P_m_1 = Fk*P_0*transpose(Fk) + Omega * Q * transpose(Omega);
    K_1 = P_m_1 * transpose(Hkp1)*inv(H*P_m_1*transpose(Hkp1)+R);
    
    % First iteration of KF Correction
    x_p_1 = x_m_1 + K_1*(yk(:,2)-Hkp1*x_m_1);
    P_p_1 = (eye(size(x_norm,1))-K_1*Hkp1)*P_m_1;
    
    % Preallocations
    kTot = size(yk,2)-1;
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
        [~,~,Hkp1,~,~] = ...
        linearizeDTMatrices(X,Y,dX,dY,t+Delta_t,Delta_t,statIDvec);

        % KF Prediction
        x_m_1 = Fk*x_p_1;
        P_m_1 = Fk*P_p_1*transpose(Fk) + Omega * Q * transpose(Omega);
        K_1 = P_m_1 * transpose(Hkp1)*inv(Hkp1*P_m_1*transpose(Hkp1)+R);
        
        % KF Correction
        x_p_1 = x_m_1 + K_1*(yk(:,k+1)-Hkp1*x_m_1);
        P_p_1 = (eye(size(x_norm,1))-K_1*Hkp1)*P_m_1;
    
        % Data Save
        x_p(:,k) = x_p_1;
        sigma(:,k) = sqrt(diag(P_p_1));
        P_p_vec(:,k) = P_m_1(:);
        K_vec(:,k) = K_1(:);
    end
end
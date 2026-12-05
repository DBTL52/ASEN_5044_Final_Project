function [dx_p,sigma,P_p_vec,K_cell,S_cell,e_cell,time] = ...
    LKF_fun(xnom,delta_x,yk,Delta_t,P_0,Q,R,StatIDLA)
%LKF_fun is a linearized kalman filter used for 5044 Final Project.
%-----------------------inputs---------------------------------------------
%   xnom - (4,k) - nominal state following [x;dx;y;dy] where (x,y) are
%       the positions and (dx,dy) are their respective velocities.
%   delta_x - (4,1) - perturbation from nominal state vector
%   yk - (m,k) - k time m measurements of the spacecraft.
%   Delta_t - double - time difference for every k
%   P_0 - (4,4) - inital covariance matrix
%   Q - (2,2) - The Q matrix
%   R - (3,3) - The R Matrix
%   StatIDLA - (12,k) - Visible station ids from measurement data. This is
%       nan if staion is not visible and their ID when visible.
%-----------------------outputs--------------------------------------------
%   x_p - (4,n) - esimated positions of the spaceraft
%   sigma - (4,n) - 1 Sigma standard deviation of each position
%   P_p_vec - (16,n) - the covariance matrix in vectorized form
%   K_cell - {k} - Cell array of the K matrix for each step k
%   S_cell - {k} - Cell array of the S matrix for each step k
%   e_cell - {k} - Cell array of the e vector for each step k
%   time - (1,k) - time vector

    % Make time vector
    time = (0:(size(xnom,2)-1)) .* Delta_t;
    
    % Preallocations
    kTot = size(time,2);
    dx_p = nan(size(delta_x,1),kTot);
    sigma = nan(size(delta_x,1),kTot);
    P_p_vec = nan(size(P_0(:),1),kTot);
    K_cell = cell(kTot,1);
    S_cell = cell(kTot,1);
    e_cell = cell(kTot,1);
    
    % Add in first iteration
    dx_p(:,1) = delta_x;
    sigma(:,1) = sqrt(diag(P_0));
    P_p_vec(:,1) = P_0(:);
    K_cell{1} = [];
    S_cell{1} = [];
    e_cell{1} = [];

    % Prep first interation
    dx_p_1 = delta_x;
    P_p_1 = P_0;
    
    % Filter
    for k = 2:kTot
        % Get current time
        t = time(k);
        
        % Get visibiliy
        ids = StatIDLA(~isnan(StatIDLA(:,k)),k);
        y_norm = nomMeas(xnom(:,k),time(k),ids);

        % Get current diplacement measurement
        delta_y = yk{k}-y_norm;
        delta_y(3:3:end) = wrapToPi(delta_y(3:3:end));

        % Get time matrices
        [Fk,~,~,~,Omega] = linearizeDTMatrices(xnom(1,k-1),xnom(3,k-1),...
            xnom(2,k-1),xnom(4,k-1),time(k-1),Delta_t,1);
        [~,~,Hkp1,~,~] = linearizeDTMatrices(xnom(1,k),xnom(3,k),...
            xnom(2,k),xnom(4,k),t,Delta_t,ids);

        % KF Prediction
        dx_m_1 = Fk*dx_p_1;
        P_m_1 = Fk*P_p_1*transpose(Fk) + Omega * Q * transpose(Omega);

        % Check if yk is empty
        if isempty(yk{k})
            dx_p_1 = dx_m_1;
            P_p_1 = P_m_1;
            K_cell{k} = [];
            S_cell{k} = [];
            e_cell{k} = [];
        else
            % Reformat R to fit Y
            Rf = kron(eye(numel(ids)),R);
    
            % Calc K
            K_1 = P_m_1 * transpose(Hkp1)/(Hkp1*P_m_1*transpose(Hkp1)+Rf);
            
            % KF Correction
            dx_p_1 = dx_m_1 + K_1*(delta_y-Hkp1*dx_m_1);
            P_p_1 = (eye(size(xnom,1))-K_1*Hkp1)*P_m_1;

            % Relavent data save
            K_cell{k} = K_1;
            S_cell{k} = Hkp1*P_m_1*transpose(Hkp1)+Rf;
            e_cell{k} = yk{k} - y_norm - Hkp1*dx_m_1;
        end



        % Mega Data Save
        dx_p(:,k) = dx_p_1;
        sigma(:,k) = sqrt(diag(P_p_1));
        P_p_vec(:,k) = P_p_1(:);
    end
end
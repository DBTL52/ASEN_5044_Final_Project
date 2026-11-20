function [F,G,H,M,Omega] = ...
    linearizeDTMatrices(X,Y,dX,dY,time,Delta_t,StationIDvec)
%linearizeDTMatrices is a function that takes in the CT model matrices and
%   outputs the DT Matrices.
%-----------------------inputs---------------------------------------------
%   X,Y - X and Y position of the spacecraft
%   dX,dY - X and Y velocity of the spacecraft
%   Time - time in seconds
%   Delta_t - time per time step
%   StationIDvec - The vector of Station ID numbers in order to appear on
%       the H matrix.
%-----------------------outputs--------------------------------------------
%   F,G - F and G Matrices associated with the DT model 
%       x(k+1) = Fx(k) + Gu(k)
%   H,M - H and M Matrices associated with the measurement DT model 
%       y(k) = Cx(k) + Du(k)
%   Omega - Process noise to covariance matrix

% Calculate the CT Matrices
[A,B,C,D,Gamma] = CTMatrices(X,Y,dX,dY,time,StationIDvec);

% Set easy matrices
H = C;  M = D;

% Find F
F = eye(size(A)) + Delta_t .* A;

% Find G
G = Delta_t .* B;

% Find Omega
Omega = Delta_t .* Gamma;

end
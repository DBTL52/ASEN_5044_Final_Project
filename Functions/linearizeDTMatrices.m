function [F,G,H,M,Omega] = linearizeDTMatrices(A,B,C,D,Gamma,Delta_t)
%linearizeDTMatrices is a function that takes in the CT model matrices and
%   outputs the DT Matrices.
%-----------------------inputs---------------------------------------------
%   A,B - A and B Matrices associated with the CT model dx = Ax + Bu
%   C,D - C and D Matrices associated with the measurement CT model 
%       y = Cx + Du
%   Gamma - Process noise to state matrix
%   Delta_t - The time step for every k
%-----------------------outputs--------------------------------------------
%   F,G - F and G Matrices associated with the DT model 
%       x(k+1) = Fx(k) + Gu(k)
%   H,M - H and M Matrices associated with the measurement DT model 
%       y(k) = Cx(k) + Du(k)
%   Omega - Process noise to covariance matrix

% Set easy matrices
H = C;  M = D;

% Find F
F = eye(size(A)) + Delta_t .* A;

% Find G
G = Delta_t .* B;

% Find Omega
Omega = Delta_t .* Gamma;

end
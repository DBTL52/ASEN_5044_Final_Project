function [F,G,H,M,Q] = linearizeDTMatrices(A,B,C,D,Gamma,W,Delta_t)
%linearizeDTMatrices is a function that takes in the CT model matrices and
%   outputs the DT Matrices via Van Loan's method.
%-----------------------inputs---------------------------------------------
%   A,B - A and B Matrices associated with the CT model dx = Ax + Bu
%   C,D - C and D Matrices associated with the measurement CT model 
%       y = Cx + Du
%   Gamma - Process Noise matrix
%   W - Measurment Noise matrix
%   Delta_t - The time step for every k
%-----------------------outputs--------------------------------------------
%   F,G - F and G Matrices associated with the DT model 
%       x(k+1) = Fx(k) + Gu(k)
%   H,M - H and M Matrices associated with the measurement DT model 
%       y(k) = Cx(k) + Du(k)
%   Q - DT Process covariance

% Set easy matrices
H = C;  M = D;

% Make block matrix Z
Z = Delta_t.*[-A, Gamma*W*transpose(Gamma); zeros(size(A)), transpose(A)];

% Compute Matrix Exponental
eZ = expm(Z);

% Extract F
F = transpose( eZ(end-size(A,1):end, end-size(A,1):end) );

% Extract F^(-1) * Q
FQ = eZ(1:size(A,1), end-size(A,1):end);

% Get Q
Q = F*FQ;

% Assuming ZOH, Make Ahat matrix with delta t
Ahat = Delta_t.*[A,B; zeros(size(A)),zeros(size(B))];

% Calculate Matrix Exponental
eAt = expm(Ahat);

% Get G and check F
G = eAt(end-size(A,1):end, 1:size(A,2));
Ftest = eAt(1:size(A,1), 1:size(A,2));
if ~isequal(F,Ftest)
    warning("F matrices do NOT match")
end

end
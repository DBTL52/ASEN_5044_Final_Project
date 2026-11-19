function [F,G,H,M] = linearizeDTMatrices(A,B,C,D,Delta_t)
%linearizeDTMatrices is a function that takes in the CT model matrices and
%   outputs the DT Matrices.
%-----------------------inputs---------------------------------------------
%   A,B - A and B Matrices associated with the CT model dx = Ax + Bu
%   C,D - C and D Matrices associated with the measurement CT model 
%       y = Cx + Du
%   Delta_t - The time step for every k
%-----------------------outputs--------------------------------------------
%   F,G - F and G Matrices associated with the DT model 
%       x(k+1) = Fx(k) + Gu(k)
%   H,M - H and M Matrices associated with the measurement DT model 
%       y(k) = Cx(k) + Du(k)

% Set easy matrices
H = C;  M = D;

% Assuming ZOH, Make Ahat matrix with delta t
Ahat = [A,B; zeros(size(B,2),size(B,1)),zeros(size(B,2),size(B,2))];

% Calculate Matrix Exponental
eAt = expm(Delta_t.*Ahat);

% Get G and check F
G = eAt(end-size(B,1):end, 1:size(B,2));
F = eAt(1:size(A,1), 1:size(A,2));

end
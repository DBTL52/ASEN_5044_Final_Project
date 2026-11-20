function [A,B,C,D,Gamma] = CTMatrices(X,Y,dX,dY,time,StationIDvec)
%linearizeDTMatrices is a function that takes in the CT model matrices and
%   outputs the DT Matrices.
%-----------------------inputs---------------------------------------------
%   X,Y - X and Y position of the spacecraft
%   dX,dY - X and Y velocity of the spacecraft
%   Time - time in seconds
%   StationIDvec - The vector of Station ID numbers in order to appear on
%       the C matrix.
%-----------------------outputs--------------------------------------------
%   A,B - A and B Matrices associated with the CT model dx = Ax + Bu
%   C,D - C and D Matrices associated with the measurement CT model 
%       y = Cx + Du
%   Gamma - Process noise to state matrix

% Bring in constants
mu = 398600;

% Make A Matrix
A21 = -( mu*(Y.^2 - 2*X.^2) ) / ( X.^2 + Y.^2 ).^(5/2);
A43 = -( mu*(X.^2 - 2*Y.^2) ) / ( X.^2 + Y.^2 ).^(5/2);

A23 = ( 3*mu*X*Y ) / ( X.^2 + Y.^2 ).^(5/2);
A41 = ( 3*mu*X*Y ) / ( X.^2 + Y.^2 ).^(5/2);

A = [0,1,0,0; A21,0,A23,0; 0,0,0,1; A41,0,A43,0];

% Make B Matrix
B = [0,0; 1,0; 0,0; 0,1];

% Make Gamma Matrix
Gamma = [0,0; 1,0; 0,0; 0,1];

% Tracking Stations
RE = 6378;  wE = 2*pi/86400;
theta_0 = @(I) (I-1) * pi/6;
X_i = @(t,I) RE*cos(wE*t + theta_0(I));
Y_i = @(t,I) RE*sin(wE*t + theta_0(I));
dX_i = @(t,I) -RE*wE*sin(wE*t + theta_0(I));
dY_i = @(t,I) RE*wE*cos(wE*t + theta_0(I));

% Measurement Error Vector Elements
rho_i = @(X_t,Y_t,t,I) sqrt( (X_t-X_i(t,I)).^2 + (Y_t-Y_i(t,I)).^2 );

% C Matrix 
nstations = length(StationIDvec);
C = nan(3*nstations,4);
startidx = 1;
for idx = 1:nstations
    % Pull this station
    StationID = StationIDvec(idx);

    % Calc this station's C matrix
    Xdiff = X-X_i(time,StationID);   dXdiff = dX - dX_i(time,StationID);
    Ydiff = Y-Y_i(time,StationID);   dYdiff = dY - dY_i(time,StationID);
    C11 = Xdiff/sqrt( Xdiff.^2 + Ydiff.^2 );
    C13 = Ydiff/sqrt( Xdiff.^2 + Ydiff.^2 );
    
    rho = rho_i(X,Y,time,StationID);
    C21 = ( (rho.^2)*dXdiff - ( Xdiff*dXdiff + Ydiff*dYdiff )*Xdiff )/rho.^3;
    C23 = ( (rho.^2)*dYdiff - ( Xdiff*dXdiff + Ydiff*dYdiff )*Ydiff )/rho.^3;
    C22 = Xdiff/rho;
    C24 = Ydiff/rho;
    
    C31 = -Ydiff/rho.^2;
    C33 = Xdiff/rho.^2;
    
    Ctemp = [C11, 0, C13, 0; C21, C22, C23, C24; C31, 0, C33, 0];

    % Add into C matrix
    C(startidx:startidx+2,:) = Ctemp;

    % Update starting row
    startidx = startidx+3;
end

% D Matrix
D = zeros(3,2);

end
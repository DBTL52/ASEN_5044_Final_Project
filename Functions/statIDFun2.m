function [stationIDvec,rhoVec,rhoDotVec, phiVec] = statIDFun2(x,t)
%statIDFun is a function that takes in a time and calculates the stations
%   that are visible at that time.
%-----------------------inputs---------------------------------------------
%   x - state vector of the spacecraft  
%   t - current time 
%-----------------------outputs--------------------------------------------
%   stationIDvec - vector of visible stations ID
%   rhoVec - relative range of visible stations
%   rhoDotVec - range rate of visible stations
%   phiVec - elevation angle of visible stations
%----------------------- other --------------------------------------------
%   X,Y - the X and Y positions of the spacecraft
%   Xdot,Ydot - the X and Y velocities of the spacecraft

% Make the stations and constants
stations = transpose(1:12); RE = 6378;  wE = 2*pi/86400;

% parse out state vector components
X = x(1); Y = x(3);
Xdot = x(2); Ydot = x(4);

% Make theta_0 vector from OD assignment
theta_0 = (stations - 1).*(pi/6);

% Make Xi Yi position vectors
Xi = RE.*cos(wE*t + theta_0);
Yi = RE.*sin(wE*t + theta_0);
Xidot = -RE.*wE.*sin(wE*t + theta_0);
Yidot =  RE.*wE.*cos(wE*t + theta_0);

% Make Phi for the stations
phi = atan2((Y-Yi),(X-Xi));

% Make theta_i
theta_i = atan2(Yi,Xi);

% compute rho and rhoDot
rho = nan(size(stations)); rhoDot = nan(size(stations));
for i=1:length(stations)
    rho(i) = sqrt((X-Xi(i))^2+(Y-Yi(i))^2);
    rhoDot(i) = ((X-Xi(i))*(Xdot-Xidot(i)) + ...
                (Y-Yi(i))*(Ydot-Yidot(i)))/rho(i);
end

% See what stations are in the range theta_i +\- pi/2
stationIDvec = nan(size(stations));
rhoVec = nan(size(stations)); rhoDotVec = nan(size(stations));
phiVec = nan(size(stations));
for idx = 1:length(stationIDvec)
    % tempBool = phi(idx) >= theta_i(idx)-pi/2 & phi(idx) <=
    % theta_i(idx)+pi/2; ignore since caused angle wrap
    tempBool = abs(wrapToPi(phi(idx)-theta_i(idx)))<=pi()/2;
    if tempBool
        stationIDvec(idx) = idx; phiVec(idx) = phi(idx);
        rhoVec(idx) = rho(idx); rhoDotVec(idx) = rhoDot(idx);
    end
end

end
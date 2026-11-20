function stationIDvec = statIDFun(X,Y,t)
%statIDFun is a function that takes in a time and calculates the stations
%   that are visible at that time.
%-----------------------inputs---------------------------------------------
%   X,Y - the X and Y positions of the spacecrafy
%   t - current time 
%-----------------------outputs--------------------------------------------
%   stationIDvec - vector of visible stations

% Make the stations and constants
stations = transpose(1:12); RE = 6378;  wE = 2*pi/86400;

% Make theta_0 vector from OD assignment
theta_0 = (stations - 1).*(pi/6);

% Make Xi Yi position vectors
Xi = RE.*cos(wE*t + theta_0);
Yi = RE.*sin(wE*t + theta_0);

% Make Phi for the stations
phi = atan2((Y-Yi),(X-Xi));

% Make theta_i
theta_i = atan2(Yi,Xi);

% See what stations are in the range theta_i +\- pi/2
stationIDvec = find(phi > theta_i-pi/2 & phi < theta_i+pi/2);

% Archived method to see what stations are in the range theta_i +\- pi/2
% stationIDvec = nan(size(stations));
% for idx = 1:length(stationIDvec)
%     tempBool = phi(idx) > theta_i(idx)-pi/2 & phi(idx) < theta_i(idx)+pi/2;
%     if tempBool
%         stationIDvec(idx) = idx;
%     end
% end
% stationIDvec = stationIDvec(~isnan(stationIDvec));
end
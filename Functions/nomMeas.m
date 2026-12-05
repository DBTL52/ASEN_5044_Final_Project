function y_nom = nomMeas(x,t,ids)
%nomMeas nominal [rho;rhodot;phi] for each station in ids, station-major,
%   regardless of whether the nominal orbit "sees" that station.
%-----------------------inputs---------------------------------------------
%   x - (4,1) - nominal state at current time
%   t - double - current time
%   ids - (n,1) - n station id who are nominally visible
%-----------------------outputs--------------------------------------------
%   y_nom - (3,1) - nominal measurements at time t

% Given constants
RE = 6378;  wE = 2*pi/86400;

% Preallocation
y_nom = nan(3*length(ids),1);

% Get the measurements for each station
for i = 1:numel(ids)
    % Calc station info
    th  = wE*t + (ids(i)-1)*pi/6;
    Xs  = RE*cos(th);      
    Ys  = RE*sin(th);
    dXs = -RE*wE*sin(th);  
    dYs =  RE*wE*cos(th);
    
    % Compare to sat
    dX  = x(1)-Xs;         
    dY  = x(3)-Ys;
    
    % Measurements
    rho = hypot(dX,dY);
    drho = (dX*(x(2)-dXs) + dY*(x(4)-dYs))/rho;

    phi = atan2(dY,dX);
    y_nom(3*i-2:3*i) = [rho; drho; phi];
end
end
function [visBool,elRdR] = visMeasure(t,X)
%visMeasure takes in the time and position of our satellite and gets
%important visibility and measurement data for each station
%-----------------------inputs---------------------------------------------
%   t - double - current time 
%   X - double(N,4) - state vector [x;dx;y;dy]
%-----------------------outputs--------------------------------------------
%   visBool - boolean - 1s and 0s associated with visible satellites at a
%   given timestep
%   elRdR - double(3,12,N) -  range, range rate data, phi

%Constants
wE = 2*pi/86400; %Earth rotation rate
RE = 6378; % Earth radius
stations = transpose(1:12); %station numbers

%Pre-allocating 3D array for ground station positions and measurements
N = size(X,1);
statPos = nan(3,12,N);
elRdR = nan(3,12,N); 
visBool = zeros(N,12);

for i = 1:size(X,1)
    %Pulling out state components
    x = X(i,1);
    dx = X(i,2);
    y = X(i,3);
    dy = X(i,4);

    %Determining station position
    theta0 = (stations-1)*(pi/6);
    Zi = wE*t(i)+theta0;
    Xi = RE.*cos(Zi);
    Yi = RE.*sin(Zi);
    statPos(:,:,i) = [Xi';Yi';Zi'];

    %Determining Visible Satellites
    stationIDvec = statIDFun([x,dx,y,dy]',t(i));

    for j = stationIDvec(~isnan(stationIDvec))
        visBool(j)=1;
        %Satellite Speeds
        dxsi = -wE*statPos(2,j,i);
        dysi =  wE*statPos(1,j,i);
        %Necessary Measurements
        phi = atan2((y-statPos(2,j,i)),(x-statPos(1,j,i)));
        R = sqrt((x-statPos(1,j,i)).^2 + (y-statPos(2,j,i)).^2);
        dR = ((x-statPos(1,j,i)).*(dx-dxsi)+(y-statPos(2,j,i)).*(dy-dysi))./R;
        %Allocating to our measurment vector
        elRdR(:,j,i) = [R;dR;phi];
    end
    
end



end


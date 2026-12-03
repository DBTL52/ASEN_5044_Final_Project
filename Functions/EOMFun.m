function [dX] = EOMFun(t,X,u,mu)
%EOMFun is the equations of motion function that can be used in a Numerical
%integrator (like ode45) to simulate the dynamics of our system
%-----------------------inputs---------------------------------------------
%   t - double - time variable used for integrator
%   X - double (4n,1) - state vector (velocities and positions) where n is
%       the number of satellites
%   u - double (2,1) - added acceleartion vector
%   mu - gravitational parameter
%-----------------------outputs--------------------------------------------
%   dX - double (4,1) - rates of change for each memeber of our state

%Defining control u
if isempty(u)
    u = zeros(size(X,1)/2,1);
end

%Finding rates of change for each satellite
dX = zeros(size(X));
for i = 1:numel(X)/4
    %Indexing Variable for our satellite
    j = 4*i-3;
    %Pulling out orbit elements
    x = X(j);
    dx = X(j+1);
    y = X(j+2);
    dy = X(j+3);
    %Orbital Equations of motion
    xOrb = -mu/(sqrt(x^2 + y^2))^3;
    ddx = x*xOrb +u(ceil(j/2));
    yOrb = -mu/(sqrt(x^2 + y^2))^3;
    ddy = y*yOrb+u(ceil(j/2)+1);
    %Allocating into rate of Change Vector
    dX(j:j+3) = [dx,ddx,dy,ddy]';
end


end


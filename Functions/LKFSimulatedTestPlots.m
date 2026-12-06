function LKFSimulatedTestPlots(X_0,Y_0,dX_0,dY_0,Delta_t,Qtrue,Rtrue)
%LKFSimulatedTestPlots is a function that when ran uses our simulated data
%   to test the LKF made for this project.
%-----------------------inputs---------------------------------------------
%   X_0,Y_0 - X and Y position of the spacecraft
%   dX_0,dY_0 - X and Y velocity of the spacecraft
%   Delta_t - time in seconds for every k step
%   Qtrue, Rtrue - Q and R matrices given in data

% Run sim
dx0 = [0;0.075;0;-0.021];
[~,~,~,~,xnom,yla,~,StatIDLA] = ...
    SimulateDynamics(X_0,Y_0,dX_0,dY_0,dx0,false);

% Guessed P_0
P_0 = diag([10^2, 0.1^2, 10^2, 0.1^2]);

% Get yk
yk = threeD2Cell(yla);

% LKF
perturb_x0 = [0;0.075;0;-0.021];
[dx_p,sigma,~,~,~,~,time] = ...
     LKF_fun(xnom,perturb_x0,yk,Delta_t,P_0,Qtrue,Rtrue,StatIDLA);

% Plot the LKF using Simulated Data
x_p = xnom + dx_p;
figure(name = "SimState")
tiles = tiledlayout(4,1);
nexttile
plot(time,x_p(1,:),DisplayName="LKF")
hold on
plot(time,xnom(1,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$X$",Interpreter="latex")

nexttile
plot(time,x_p(2,:),DisplayName="LKF")
hold on
plot(time,xnom(2,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$\dot{X}$",Interpreter="latex")

nexttile
plot(time,x_p(3,:),DisplayName="LKF")
hold on
plot(time,xnom(3,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$Y$",Interpreter="latex")

nexttile
plot(time,x_p(4,:),DisplayName="LKF")
hold on
plot(time,xnom(4,:),'--',DisplayName="NonLinear Sim")
hold off
legend()
title("$\dot{Y}$",Interpreter="latex")

xlabel("Time [s]")
title(tiles,"LKF Using Simulated Data")

% Save figure
figName = get(gcf,"Name");
saveas(gcf, pwd + "\Figures\" + figName + ".png")

figure(name="SimResiduals")
tiles = tiledlayout(4,1);
nexttile
plot(time,dx_p(1,:))
title("$\delta X$",Interpreter="latex")

nexttile
plot(time,dx_p(2,:))
title("$\delta\dot{X}$",Interpreter="latex")

nexttile
plot(time,dx_p(3,:))
title("$\delta Y$",Interpreter="latex")

nexttile
plot(time,dx_p(4,:))
title("$\delta\dot{Y}$",Interpreter="latex")

xlabel("Time [s]")
title(tiles,"LKF Residuals Using Simulated Data")

% Save figure
figName = get(gcf,"Name");
saveas(gcf, pwd + "\Figures\" + figName + ".png")
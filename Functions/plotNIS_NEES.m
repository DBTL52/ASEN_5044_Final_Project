function [] = plotNIS_NEES(bounds,ebar3,ebar6,NEES_ebar,NEES_bounds,time,type,name)
%PLOTNIS_NEES Summary of this function goes here
%   Detailed explanation goes here

figure(name="NIS3Full")
plot(time,ebar3,'o'); hold on
plot(time,bounds(1,:),'r--'); plot(time,bounds(2,:),'r--'); hold off
grid minor
title(type + " Full NIS Results for 1 Station w/" + name, Interpreter="latex")

figure(name="NIS3")
plot(time,ebar3,'o'); hold on
plot(time,bounds(1,:),'r--'); plot(time,bounds(2,:),'r--'); hold off
ylim([1,5])
xlim([0 5000])
grid minor
title(type + " Initial NIS Results for 1 Station w/" + name, Interpreter="latex")

figure(name="NIS6Full")
plot(time,ebar6,'x'); hold on
plot(time,bounds(3,:),'r--'); plot(time,bounds(4,:),'r--'); hold off
grid minor
title(type + " Full NIS Results for 2 Stations w/" + name, Interpreter="latex")

figure(name="NIS6")
plot(time,ebar6,'x'); hold on
plot(time,bounds(3,:),'r--'); plot(time,bounds(4,:),'r--'); hold off
ylim([4,8])
xlim([0 5000])
grid minor
title(type + " Initial NIS Results for 2 Stations w/" + name, Interpreter="latex")

figure(name = "NEESE")
plot(time,NEES_ebar,'o')
hold on
yline(NEES_bounds(1),'k--')
yline(NEES_bounds(2),'k--')
hold off
grid minor
title(type + " Full NEES Results w/" + name, Interpreter="latex")

figure(name = "NEESE")
plot(time,NEES_ebar,'o')
hold on
yline(NEES_bounds(1),'k--')
yline(NEES_bounds(2),'k--')
hold off
ylim([2,7])
xlim([0 5000])
grid minor
title(type + " Initial NEES Results w/ " + name, Interpreter="latex")

end


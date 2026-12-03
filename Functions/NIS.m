function [bounds,ebar3,ebar6] = NIS(MCStruct,P0,a,Q,R,type)
%NIS Summary of this function goes here
%   Detailed explanation goes here

%% Deteriming which Filter
if matches(type,"LKF")
    KF = @LKF;
elseif matches(type, "EKF")
    KF = @EKF;
else
    error("Must supply type name")
end


end


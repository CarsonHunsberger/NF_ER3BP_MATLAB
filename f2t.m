function result = f2t(states)
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% f2t - True anomaly to time
%   This function takes in an array of true anomalies (or states in the
%   rotating-pulsating frame) and outputs and array of non-dimensional
%   times (or non-dimensional states in the rotating frame with time as
%   the independent variable).
% 
%   Syntax:
%       t = f2t(f)
% 
%   Input Arguments:
%       f - Array of true anomalies (1xN or Nx1)
%               [f1,f2,...,fN]
%                       or
%           Array of non-dimensional rotating-pulsating states (Nx7 or 7xN)
%               [x,y,z,xdot,ydot,zdot,f;...]
% 
%   Output Arguments:
%       t - Array of non-dimensional times (1xN or Nx1)
%               [t1,t2,...,tN]
%                       or
%           Array of non-dimensional rotating states (Nx7 or 7xN)
%               [X,Y,Z,X',Y',Z',t;...] where ()' => time derivative
% 
%   Note: This function assumes that a true anomaly of f=0 corresponds to
%   a time of t=0.
% 
% Made by: Carson Hunsberger 02/04/2026
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
checkNFloaded();
[~,e] = getNFparams();

[len,width] = size(states);
if (len==1) || (width==1)
    result = reshape(zeros(1,length(states)),size(states));
    for n=1:length(states)
        r = floor(abs(states(n))/(2*pi))*sign(states(n));
        f = states(n) - r*2*pi;
        M = wrapTo2Pi(atan2(sqrt(1-e^2)*sin(f),e+cos(f))-e*(sqrt(1-e^2)*sin(f))/(1+e*cos(f)));
        if sign(states(n)) < 0 && abs(M)>1e-14
            M = M - 2*pi;
        end
        t = (M+r*2*pi);

        result(n) = t;
    end

elseif (len==7) || (width==7)
    
    flag = 0;
    if len==7
        states = states.';
        flag = 1;
        result = zeros(width,7);
    else
        result = zeros(len,7);
    end
    result(:,1:6) = states(:,1:6);
    scale = (1-e^2)./(1+e*cos(states(:,7)));
    result(:,1:3) = result(:,1:3).*scale;
    fdot = (1+e*cos(states(:,7))).^2/((1-e^2)^(3/2));
    scale2 = ((1-e^2)*e*sin(states(:,7)))./((1+e*cos(states(:,7))).^2);
    result(:,4:6) = states(:,1:3).*scale2.*fdot + states(:,4:6).*scale.*fdot;
    for n=1:length(states(:,7))
        r = floor(abs(states(n,7))/(2*pi))*sign(states(n,7));
        f = states(n,7) - r*2*pi;
        M = wrapTo2Pi(atan2(sqrt(1-e^2)*sin(f),e+cos(f))-e*(sqrt(1-e^2)*sin(f))/(1+e*cos(f)));
        if sign(states(n,7)) < 0
            M = M - 2*pi;
        end
        t = (M+r*2*pi);
        result(n,7) = t;
    end
    if flag
        result = result.';
    end
end




end
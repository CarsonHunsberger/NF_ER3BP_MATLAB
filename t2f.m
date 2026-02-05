function f = t2f(t)
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% t2f - Time to true anomaly
%   This function takes in an array of non-dimensional times (or 
%   non-dimensional states in the rotating frame) and outputs and array of
%   true anomalies (or non-dimensional states in the rotating-pulsating
%   frame with true anomaly as the independent variable).
% 
%   Syntax:
%       f = t2f(t)
% 
%   Input Arguments:
%       f - Array of non-dimensional times (1xN or Nx1)
%               [t1,t2,...,tN]
%                       or
%           Array of non-dimensional rotating states (Nx7 or 7xN)
%               [X,Y,Z,X',Y',Z',t;...] where ()' => time derivative
% 
%   Output Arguments:
%       f - Array of true anomalies (1xN or Nx1)
%               [f1,f2,...,fN]
%                       or
%           Array of non-dimensional rotating-pulsating states (Nx7 or 7xN)
%               [x,y,z,xdot,ydot,zdot,f;...]
% 
%   Note: This function assumes that a time of t=0 corresponds to a true
%   anomaly of f=0.
% 
% Made by: Carson Hunsberger 02/04/2026
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
checkNFloaded();
[~,e] = getNFparams();

[len,width] = size(t);
if (len==1) || (width==1)
    M = rem(t,2*pi);
    E = M;
    beta = e/(1+sqrt(1-e^2));
    f = zeros(size(t));
    
    for n=1:length(t)
        error = 1;
    
        while abs(error) > 1e-15
            E(n) = E(n) - (E(n)-e*sin(E(n))-M(n))/(1-e*cos(E(n)));
            error = E(n)-e*sin(E(n))-M(n);
        end
        f(n) = wrapTo2Pi(E(n)+2*atan2(beta*sin(E(n)),1-beta*cos(E(n))));
        if sign(t(n)) < 0 && M(n)
            f(n) = f(n)-2*pi;
        end
    end
    
    f = f+(floor(abs(t)/(2*pi)))*2*pi.*sign(t);
elseif (len==7) || (width==7)
    flag = 0;
    if len==7
        t = t.';
        flag = 1;
        f = zeros(width,7);
    else
        f = zeros(len,7);
    end
    M = rem(t(:,7),2*pi);
    E = M;
    beta = e/(1+sqrt(1-e^2));
    for n=1:length(f)
        error = 1;
        while abs(error) > 1e-15
            E(n) = E(n) - (E(n)-e*sin(E(n))-M(n))/(1-e*cos(E(n)));
            error = E(n)-e*sin(E(n))-M(n);
        end
        f(n,7) = wrapTo2Pi(E(n)+2*atan2(beta*sin(E(n)),1-beta*cos(E(n))));
        if sign(t(n,7)) < 0 && M(n)
            f(n,7) = f(n,7)-2*pi;
        end
    end
    f(:,7) = f(:,7)+(floor(abs(t(:,7))/(2*pi)))*2*pi.*sign(t(:,7));
    f(:,1:6) = t(:,1:6);
    scale = (1+e*cos(f(:,7)))/(1-e^2);
    scale2 = -e*sin(f(:,7))/(1-e^2);
    f(:,1:3) = t(:,1:3).*scale;
    fdotinv = ((1-e^2)^(3/2))./((1+e*cos(f(:,7))).^2);
    f(:,4:6) = t(:,1:3).*scale2+t(:,4:6).*scale.*fdotinv;
    if flag
        f = f.';
    end

end
function RTB = RTBprop(fspan,RTB0)
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% RTBprop - Elliptic restricted three-body (RTB) propagation
%   This function takes an initial state in the ER3BP frame and
%   propagates it according to the ER3BP equations of motion and returns
%   the propagated state at user-specified true anomalies.
% 
%   Syntax:
%       RTB = RTBprop(fspan,RTB0)
% 
%   Input Arguments:
%       fspan - Vector of true anomalies (Nx1 or 1xN)
%       RTB0 - Initial elliptic restricted three-body state (7x1 or 1x7)
%               [x,y,z,xdot,ydot,zdot,f]
% 
%   Output Arguments:
%       RTB - Propagated state at specified times (Nx7)
%               [x,y,z,xdot,ydot,zdot,f;...]
% 
%   Note: All values should be in non-dimensional units
% 
% Made by: Carson Hunsberger 02/02/2026
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
arguments
    fspan {mustBeVector}
    RTB0 {mustBeVector}
end
if ~(fspan(1)==RTB0(7))
    error('True anomalies must match')
end
opts = odeset('RelTol',1e-13,'AbsTol',1e-22);
[mu,e] = getNFparams();
[~,RTB] = ode113(@(t,x)ER3BP(t,x,e,mu),fspan,RTB0,opts);
end
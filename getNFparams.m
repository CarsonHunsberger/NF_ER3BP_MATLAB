function [mu,e,sys,N] = getNFparams(flag,opts)
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% getNFparams - Get normal form parameters
%   This is an internal function that returns the CR3BP mass parameter (mu)
%   and the normal form truncation degree (N) used to generate the current
%   normal form data. While it is an internal function, the user can use it
%   freely with the following syntax.
% 
%   Syntax:
%       [mu,e,sys,N] = getNFparams();
% 
%   Output Arguments:
%       mu  - Mass parameter of the CR3BP (m2/(m1+m2))
%       e   - Eccentricity of the primaries
%       sys - Name of the system (e.g., "EM" => Earth-Moon system)
%       N   - Normal form truncation degree (terms of order > N removed)
% 
%   Note: If this function is called prior to loading in normal form data,
%   an empty vector will be returned.
%               
% Made by: Carson Hunsberger 02/02/2026
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

arguments
    flag int8 = 0
    opts.sys = nan
    opts.mu = nan
    opts.e = nan
    opts.N = nan
end

persistent sysval
persistent muval
persistent eval
persistent Nval

if flag
    sysval = opts.sys;
    muval = opts.mu;
    eval = opts.e;
    Nval = opts.N;
end

sys = sysval;
mu = muval;
e = eval;
N = Nval;
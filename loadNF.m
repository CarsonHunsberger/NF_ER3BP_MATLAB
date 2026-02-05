function loadNF(sys,N)
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% loadNF - Load in normal form data
%   This is an internal function that calls several other internal
%   functions to properly load in and store normal form data for the
%   desired CR3BP mass parameter and normal form truncation degree.
% 
%   Syntax:
%       loadNF(sys,N);
% 
%   Input Arguments:
%       sys - Name of the system (e.g., "EM" => Earth-Moon system)
%       N - Normal form truncation degree (terms of order > N removed)
% 
%   Notes: If mu or N are unspecified, default values of 0.012154 and 11
%          will be taken.
%          
%          If loadNF is not called prior to using the other functions, data
%          corresponding to the default values will be loaded in.
% 
%          The user is encouraged to manually set the default values within
%          this file if they frequently use a particular configuration.
%               
% Made by: Carson Hunsberger 02/02/2026
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
arguments
    sys string = 'EM'
    N double = 10
end
data = getNFdata(sys,N,1);
getNFparams(1,sys=sys,mu=data{1}{1}.mu,e=data{1}{1}.e,N=N);
checkNFloaded(0); %sets flag to true
end
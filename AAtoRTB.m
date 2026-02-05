function RTB = AAtoRTB(AA,options)
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% AAtoRTB - Action-angle (AA) to elliptic restricted three-body (RTB)
%           transform
% 
%   This function takes action-angle states and transforms them into
%   non-dimensional ER3BP states.
% 
%   Syntax:
%       RTB = AAtoRTB(AA,Lpt=1,nftype='Birkhoff',method='anl')
% 
%   Input Arguments:
%       AA - Action-angle states (7xN or Nx7)
%               [I1,I2,I3,phi1,phi2,phi3,f] (Birkhoff)
%                           or
%               [I1hat,I2hat,I3hat,theta1,theta2,theta3,f] (Resonant)
%       Lpt - Desired libration point (1, 2, or 3)
%       nftype - Normal form type ('Birkhoff' or 'Resonant')
%       method - Transformation method ('anl' or 'num')
%                   'anl': analytical
%                   'num': numerical
% 
%   Output Arguments:
%       RTB - Restricted three-body states (7xN or Nx7)
%               [x,y,z,xdot,ydot,zdot,f;...]
% 
%   Notes: The analytical and numerical transformations are similar in
%          accuracy, but the numerical approach is significantly slower.
% 
%          If Lpt, nftype, or method are unspecified, default values of 1,
%         'Birkhoff', and 'anl' will be taken, respectively. Ensure that
%          the form of AA0 and nftype match.
% 
% Made by: Carson Hunsberger 02/02/2026
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
arguments
        AA {mustBeNonempty}
        options.Lpt int8 = 1
        options.nftype string = 'Birkhoff'
        options.method string = 'anl'
end
Lpt = options.Lpt;
nftype = options.nftype;
method = options.method;
checkNFloaded();
[mu,~,sys,N] = getNFparams();
data = getNFdata(sys,N,0);

if strcmp(nftype,'Resonant')
    isResonant = 1;
    nf = 2;
else
    isResonant = 0;
    nf = 1;
end

[len,width] = size(AA);
flag = 0;
if width == 7 && ~(len==7)
    flag = 1;
    AA = AA.';
    width = len;
end
RTB = zeros(width,7);

V = data{nf}{Lpt}.V;
T1 = data{nf}{Lpt}.T1;
D = data{nf}{Lpt}.D;
P = data{nf}{Lpt}.P;
aLpt = data{nf}{Lpt}.aLpt;
anlqpNtoqp0 = data{nf}{Lpt}.anlqpNtoqp0;

GenFuncEOMseval = @(t,x,EOM)[celleval(EOM{1},x);celleval(EOM{2},x);celleval(EOM{3},x);
    celleval(EOM{4},x);celleval(EOM{5},x);celleval(EOM{6},x); 0];
temparr = 3:N;
GenFuncEOMs = data{nf}{Lpt}.GenFuncEOMs;
numqpNtoqp0 = @(x)numqptransform2(x,GenFuncEOMs,GenFuncEOMseval,1,flip(temparr));

if strcmp(method,'num')
    for n=1:width
        RTB(n,:) = qptoRTB(real(numqpNtoqp0(AAtotilde(AA(:,n),isResonant))),V,T1,D,P,aLpt,mu)';
    end
else
    for n=1:width
        RTB(n,:) = qptoRTB(sixdeval(AAtotilde(AA(:,n),isResonant),anlqpNtoqp0),V,T1,D,P,aLpt,mu)';
    end
end
if ~flag
    RTB = RTB';
end

end

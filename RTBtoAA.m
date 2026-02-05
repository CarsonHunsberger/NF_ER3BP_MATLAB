function AA = RTBtoAA(RTB,options)
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% RTBtoAA - Elliptic restricted three-body (RTB) to action-angle (AA)
%           transform
% 
%   This function takes non-dimensional CR3BP states and transforms them
%   into action-angle states.
% 
%   Syntax:
%       AA = RTBtoAA(RTB,Lpt=1,nftype='Birkhoff',method='anl')
% 
%   Input Arguments:
%       RTB - Restricted three-body states (7xN or Nx7)
%               [x,y,z,xdot,ydot,zdot,f;...]
%       Lpt - Desired libration point (1, 2, or 3)
%       nftype - Normal form type ('Birkhoff' or 'Resonant')
%       method - Transformation method ('anl' or 'num')
%                   'anl': analytical
%                   'num': numerical
% 
%   Output Arguments:
%       AA - Action-angle states (7xN or Nx7)
%               [I1,I2,I3,phi1,phi2,phi3,f] (Birkhoff)
%                           or
%               [I1hat,I2hat,I3hat,theta1,theta2,theta3,f] (Resonant)
% 
%   Notes: The numerical transformation is slower but more accurate.
% 
%          If Lpt, nftype, or method are unspecified, default values of 1,
%         'Birkhoff', and 'anl' will be taken, respectively.
% 
% Made by: Carson Hunsberger 02/02/2026
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
arguments
        RTB {mustBeNonempty}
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

[len,width] = size(RTB);
flag = 0;
if width == 7 && ~(len==7)
    flag = 1;
    RTB = RTB';
    width = len;
end
AA = zeros(width,7);

Vinv = data{nf}{Lpt}.Vinv;
T1inv = data{nf}{Lpt}.T1inv;
Dinv = data{nf}{Lpt}.Dinv;
P = data{nf}{Lpt}.P;
J6 = [zeros(3) eye(3); -eye(3) zeros(3)];
aLpt = data{nf}{Lpt}.aLpt;
anlqp0toqpN = data{nf}{Lpt}.anlqp0toqpN;

GenFuncEOMseval = @(t,x,EOM)[celleval(EOM{1},x);celleval(EOM{2},x);celleval(EOM{3},x);
    celleval(EOM{4},x);celleval(EOM{5},x);celleval(EOM{6},x);0];
temparr = 3:N;
GenFuncEOMs = data{nf}{Lpt}.GenFuncEOMs;
numqp0toqpN = @(x)numqptransform2(x,GenFuncEOMs,GenFuncEOMseval,-1,temparr);

if strcmp(method,'num')
    for n=1:width
        AA(n,:) = tildetoAA(real(numqp0toqpN(RTBtoqp(RTB(:,n),P,Dinv,T1inv,Vinv,aLpt,mu,J6))),isResonant).';
    end
else
    for n=1:width
        AA(n,:) = tildetoAA(sixdeval(RTBtoqp(RTB(:,n),P,Dinv,T1inv,Vinv,aLpt,mu,J6),anlqp0toqpN),isResonant).';
    end
end
if ~flag
    AA = AA.';
end

end
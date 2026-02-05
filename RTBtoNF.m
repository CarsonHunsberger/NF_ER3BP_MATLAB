function NF = RTBtoNF(RTB,options)
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% RTBtoNF - Elliptic restricted three-body (RTB) to normal form (NF)
%           transform
% 
%   This function takes non-dimensional CR3BP states and transforms them
%   into normal form states.
% 
%   Syntax:
%       NF = RTBtoNF(RTB,Lpt=1,nftype='Birkhoff',method='anl')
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
%       NF - Normal form states (7xN or Nx7)
%               [xtilde,ytilde,ztilde,pxtilde,pytilde,pztilde;...]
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
    nf = 2;
else
    nf = 1;
end

[len,width] = size(RTB);
flag = 0;
if width == 7 && ~(len==7)
    flag = 1;
    RTB = RTB';
    width = len;
end
NF = zeros(width,7);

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
        NF(n,:) = real(numqp0toqpN(RTBtoqp(RTB(:,n),P,Dinv,T1inv,Vinv,aLpt,mu,J6)))';
    end
else
    for n=1:width
        NF(n,:) = sixdeval(RTBtoqp(RTB(:,n),P,Dinv,T1inv,Vinv,aLpt,mu,J6),anlqp0toqpN)';
    end
end
if ~flag
    NF = NF';
end

end
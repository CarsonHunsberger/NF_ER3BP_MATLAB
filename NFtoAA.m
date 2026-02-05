function AA = NFtoAA(NF,options)
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% NFtoAA - Normal form (NF) to action-angle (AA) transform
% 
%   This function takes normal form states and transforms them into
%   action-angle states.
% 
%   Syntax:
%       AA = NFtoAA(NF,nftype='Birkhoff')
% 
%   Input Arguments:
%       NF - Normal form states (7xN or Nx7)
%               [xtilde,ytilde,ztilde,pxtilde,pytilde,pztilde,f;...]
%       nftype - Normal form type ('Birkhoff' or 'Resonant')
% 
%   Output Arguments:
%       AA - Action-angle state (7xN or Nx7)
%               [I1,I2,I3,phi1,phi2,phi3,f;...] (Birkhoff)
%                           or
%               [I1hat,I2hat,I3hat,theta1,theta2,theta3,f;...] (Resonant)
% 
%   Note: If nftype is unspecified, a default value of 'Birkhoff'
%         will be taken. Ensure that the correct nftype is used.
% 
% Made by: Carson Hunsberger 02/02/2026
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
arguments
        NF {mustBeNonempty}
        options.nftype string = 'Birkhoff'
end

nftype = options.nftype;

if strcmp(nftype,'Resonant')
    isResonant = 1;
else
    isResonant = 0;
end
[len,width] = size(NF);
flag = 0;
if width == 7 && ~(len==7)
    flag = 1;
    NF = NF';
    width = len;
end
AA = zeros(width,7);
for n=1:width
    AA(n,:) = tildetoAA(NF(:,n),isResonant).';
end
if ~flag
    AA = AA.';
end
end
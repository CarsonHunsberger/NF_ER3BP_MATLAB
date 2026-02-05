function data = getNFdata(sysval,Nval,flag)
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% getNFdata - Get normal form data
%   This is an internal function that returns the normal form data for the
%   specified values of ER3BP mass parameter and normal form truncation
%   degree.
% 
%   Syntax:
%       data = getNFdata(mu,N)
% 
%   Input Arguments:
%       sysval - Name of the system (e.g., "EM" => Earth-Moon system)
%       Nval   - Normal form truncation degree (terms of order > N removed)
% 
%   Output Arguments:
%       data - Normal form data for all available libration points and
%              nftypes.
%           Format: ('Birkhoff': 1, 'Resonant': 2)
%           data{nftype}{Lpt} - All data for a libration point + nftype
%           data{nftype}{Lpt}.mu - Mass parameter for the system
%           data{nftype}{Lpt}.e - Eccentricity of the primaries
%           data{nftype}{Lpt}.P - Floquet transformation
%           data{nftype}{Lpt}.D - Diagonalizing transformation
%           data{nftype}{Lpt}.gamma - Distance from Lpt to nearest primary
%           data{nftype}{Lpt}.GenFuncEOMs - EOMs used for numerical
%                       transformations between qp0 and qpN (NF) states
%           data{nftype}{Lpt}.aLpt - Constant used in transformation
%                       between ER3BP and qp0 states
%           data{nftype}{Lpt}.gammascale - Constant used in transformation
%                       between ER3BP and qp0 states
%           data{nftype}{Lpt}.anlqpNtoqp0 - Polynomials used to transform
%                       from qpN (NF) to qp0 states
%           data{nftype}{Lpt}.anlqp0toqpN - Polynomials used to transform
%                       from qp0 to qpN (NF) states
%           data{nftype}{Lpt}.AApartialscell - Polynomials that provide the
%                       partial derivatives of the action-angle Hamiltonian
%           data{nftype}{Lpt}.T1 - Matrix used in transformation
%                       between ER3BP and qp0 states
%           data{nftype}{Lpt}.Dinv- Matrix used in transformation
%                       between ER3BP and qp0 states
%           data{nftype}{Lpt}.Vinv - Matrix used in transformation
%                       between ER3BP and qp0 states
%           data{nftype}{Lpt}.T1inv - Matrix used in transformation
%                       between ER3BP and qp0 states
%           data{nftype}{Lpt}.HAA - Action-angle Hamiltonian
% 
%   Note: If data for the specified system or truncation degree has not
%         been generated or placed in the correct subfolder within ./data,
%         it will not be loaded in.
%               
% Made by: Carson Hunsberger 02/02/2026
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
persistent datacell
persistent sys
if isempty(sys) || flag == 1
    sys = sysval;
end
persistent N
if isempty(N) || flag == 1
    N = Nval;
end
if isempty(datacell) || flag == 1
    if ispc
        slash = '\';
    else
        slash = '/';
    end

    filepath = fileparts(mfilename('fullpath'));
    addpath(strcat(filepath,slash,'functions'));
    nftypes = {'Birkhoff','Resonant'};
    datacell = cell(1,2);
    for n = 1:2
        datacell{n} = cell(1,2);
        nftype = nftypes{n};
        for Lpt=1:2
            folderstr = strcat(filepath,slash,'data',slash,sys,slash,'N',num2str(N),slash,nftype,slash,'L',num2str(Lpt));
            foldercheck = exist(folderstr,'dir');
            if foldercheck==7
                datastr = strcat(folderstr,slash);
                datacell{n}{Lpt}.mu = load(strcat(filepath,slash,'data',slash,sys,slash,'mu.mat')).mu;
                datacell{n}{Lpt}.e = load(strcat(filepath,slash,'data',slash,sys,slash,'e.mat')).e;
                datacell{n}{Lpt}.P = load(strcat(datastr,"P.mat")).P;
                datacell{n}{Lpt}.D = load(strcat(datastr,"D.mat")).D;
                datacell{n}{Lpt}.gamma = load(strcat(datastr,"gamma.mat")).gamma;
                datacell{n}{Lpt}.GenFuncEOMs = load(strcat(datastr,"GenFuncEOMs.mat")).GenFuncEOMs;
                if Lpt==1
                    aLpt=1-datacell{n}{Lpt}.gamma;
                    gammascale = 1;
                end
                if Lpt==2
                    aLpt = 1+datacell{n}{Lpt}.gamma;
                    gammascale = 1;
                end
                if Lpt==3
                    aLpt=-datacell{n}{Lpt}.gamma;
                    gammascale = -1;
                end
                datacell{n}{Lpt}.aLpt = aLpt;
                datacell{n}{Lpt}.gammascale = gammascale;
                
                datacell{n}{Lpt}.anlqpNtoqp0 = load(strcat(datastr,"anlqpNtoqp0.mat")).anlqpNtoqp0; 
                datacell{n}{Lpt}.anlqp0toqpN = load(strcat(datastr,"anlqp0toqpN.mat")).anlqp0toqpN;

                datacell{n}{Lpt}.AApartialscell = load(strcat(datastr,"AApartialscell.mat")).AApartialscell;
                J6 = [zeros(3) eye(3); -eye(3) zeros(3)];
                datacell{n}{Lpt}.T1 = datacell{n}{Lpt}.gammascale*datacell{n}{Lpt}.gamma*eye(6);
                datacell{n}{Lpt}.T1(3,3) = datacell{n}{Lpt}.gamma;
                datacell{n}{Lpt}.T1(6,6) = datacell{n}{Lpt}.gamma;
                
                datacell{n}{Lpt}.V = [1 0 0 0 0 0; 0 1 0 0 0 0; 0 0 1 0 0 0; 0 1 0 1 0 0;-1 0 0 0 1 0; 0 0 0 0 0 1];
                datacell{n}{Lpt}.Dinv = -J6*datacell{n}{Lpt}.D'*J6;
                datacell{n}{Lpt}.Vinv = inv(datacell{n}{Lpt}.V);
                datacell{n}{Lpt}.T1inv = inv(datacell{n}{Lpt}.T1);

                datacell{n}{Lpt}.HAA = load(strcat(datastr,"HAA.mat")).HAA;
            end
        end
    end
end
data = datacell;
end
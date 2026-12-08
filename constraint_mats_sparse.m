function [PsN, qsN] = constraint_mats_sparse(N,Pu,qu,Px,qx,Pxf,qxf)
%
% CONSTRAINTS_MATS_SPARSE.M returns the MPC constraints matrices for a system that
% is subject to constraints
%
%    Pu*u(k+i|k) <= qu
%    Px*x(k+i|k) <= qx
%    Pxf*x(k+N|k) <= qxf
%
% That is, the matrices PsN, qsN from
%
%   PsN*ZN(k) <= qsN
%
% USAGE:
%
%   [PsN,qsN] = constraint_mats(N,Pu,qu,Px,qx,Pxf,qxf)
%
%
% NOTES ON USAGE
%
%   1. If there are no state constraints, specify 
%
%   Px = zeros(0,n)
%
%   where n is the state dimension, and qx, Pxf and qxf as empty arrays:
%
%   [PsN,qsN] = constraint_mats_sparse(N,Pu,qu,zeros(0,n),[],[],[])
%
%   2. If Pxf and qxf are not specified, Px and qx will be extended to the
%   terminal state. That is,
%
%   [PsN,qsN] = constraint_mats_sparse(N,Pu,qu,Px,qx,[],[])
%
%   implements
%
%   [PsN,qsN] = constraint_mats_sparse(N,Pu,qu,Px,qx,Px,qx)
%
% P. Trodden, 2025.

% number of state constraints
ncx = numel(qx);

% number of terminal constraints
ncf = numel(qxf);

% if state constraints exist, but terminal ones do not, then extend the
% former to the latter
if ncf == 0 && ncx > 0
    Pxf = Px;
    qxf = qx;
elseif ncf == 0 && ncx == 0
    Pxf = Px;
end

% See (5.112) and (5.113)
PsN = blkdiag(kron(eye(N),blkdiag(Px,Pu)),Pxf);
qsN = [kron(ones(N,1),[qx;qu]); qxf];

% return as sparse matrices
PsN = sparse(PsN);
qsN = sparse(qsN);

function [HsN] = cost_mats_sparse(Q,R,P,N)
%
% COST_MATS.M returns the MPC cost matrices for a finite-horizon objective 
% function
%
%	VN = 0.5*sum_{i=0}^{N-1} x(i)'*Q*x(i) + u(i)'*R*u(i) + x(N)'*P*x(N)
%
% That is, the matrix HsN in the SPARSE problem objective function
%
%	VN = 0.5*ZN'*HsN*ZN
%
% USAGE:
%
% 	[HsN] = cost_mats(Q,R,P,N)
%
% P. Trodden, 2025.

% See equation (5.104)
HsN = blkdiag(kron(eye(N),blkdiag(Q,R)), P);

% make sure the Hessian is symmetric
HsN=(HsN+HsN')/2;

% store as sparse matrix
HsN = sparse(HsN);

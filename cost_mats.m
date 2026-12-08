function [HN,LN,MN] = cost_mats(FN,GN,Q,R,P)
%
% COST_MATS.M returns the MPC cost matrices for a system
%
%	X = F*x + G*U
%
% with finite-horizon objective function
%
%	VN = 0.5*sum_{i=0}^{N-1} x(i)'*Q*x(i) + u(i)'*R*u(i) + x(N)'*P*x(N)
%
% That is, the matrices H, L and M in the COMPACT problem
%
%	VN = 0.5*U'*HN*U + x'*LN'*U + x'*MN*x
%
% USAGE:
%
% 	[H,L,M] = cost_mats(F,G,Q,R,P)
%
% P. Trodden, 2015, 2025.

% get dimensions
n = size(FN,2);
N = size(FN,1)/n;

% diagonalize Q and R
Qd = kron(eye(N-1),Q);
Qd = blkdiag(Qd,P);
Rd = kron(eye(N),R);

% Hessian
HN = 2*GN'*Qd*GN + 2*Rd;

% Linear term
LN = 2*GN'*Qd*FN;

% Constant term
MN = FN'*Qd*FN + Q;

% make sure the Hessian is symmetric
HN=(HN+HN')/2;

function [AsN,bsN] = predict_mats_sparse(A,B,N)
%
% PREDICT_MATS.M returns the equality constraint matrices for a system
%
%	x^+ = A*x + B*u
%
% for use in the SPARSE MPC formulation.
%
% That is, the matrices AsN and bsN from the equality constraint
%
%	AsN*ZN = bsN*x
%
% USAGE:
%
% 	[AsN,bsN] = predict_mats_sparse(A,B,N)
%
% where N is prediction horizon length.
%
% P. Trodden, 2025.

% dimensions
n = size(A,1);
m = size(B,2);

% Identity matrix of size n
In = eye(n);

% Initialize AsN as a sparse matrix for efficiency
AsN = zeros((N + 1)*n, (N + 1)*n + N*m);

% Construct the first row block
AsN(1:n, 1:n) = -In;

% Construct dynamic constraints row by row
for i = 1:N
    row_idx = (i+1)*n-(n-1):(i+1)*n;      % Row indices for block
    if i == 1
        col_x_prev = (i - 1)*n + 1 : i*n;   % Previous state x(i-1)
    else
        col_x_prev = col_x_curr;
    end
    col_u = col_x_prev(end) + (1:m);  % Control u(i-1)
    col_x_curr = col_u(end) + (1:n);   % Current state x(i)
    
    
    % Fill blocks
    AsN(row_idx, col_x_prev) = A;
    AsN(row_idx, col_x_curr) = -In;
    AsN(row_idx, col_u) = B;
end

% Construct bsN vector
bsN = zeros((N+1)*n, n);
bsN(1:n,:) = -In;

% return as sparse matrices
AsN = sparse(AsN);
bsN = sparse(bsN);

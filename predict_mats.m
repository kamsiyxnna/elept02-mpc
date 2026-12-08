function [F,G] = predict_mats(A,B,N)
%
% PREDICT_MATS.M returns the MPC prediction matrices for a system
%
%	x^+ = A*x + B*u
%
% That is, the matrices F and G from the equation
%
%	X = F*x + G*U
%
% USAGE:
%
% 	[F,G] = predict_mats(A,B,N)
%
% where N is prediction horizon length.
%
% P. Trodden, 2015. Optimized 2025.

% dimensions
n = size(A,1);
m = size(B,2);

% Allocate memory
F = zeros(n*N, n);
G = zeros(n*N, m*N);

% Precompute powers of A
A_powers = cell(N+1,1);
A_powers{1} = eye(n); % A^0
for i = 2:N+1
    A_powers{i} = A * A_powers{i-1};  % Compute A^i iteratively
end

% Construct F and G
for i = 1:N
    % Set F block
    F(n*(i-1)+(1:n), :) = A_powers{i+1};
    
    % Set G blocks
    for j = 1:i
        G(n*(i-1)+(1:n), m*(j-1)+(1:m)) = A_powers{i-j+1} * B;
    end
end

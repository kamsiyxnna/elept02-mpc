%% ========================================================================
%  Computer Exercise 4.1 -- The receding-horizon LQR control law
%
%  Produces: ce41_rhlqr.pdf
%  Requires: myrde.m  (P. Trodden / Computer Exercise 3.1)
%
%  Receding-horizon LQR applies ONLY the first gain of the finite-horizon
%  solution, K_N, at every step. So the whole controller is one constant
%  matrix, and the only question is how big N must be before K_N is a good
%  stand-in for the infinite-horizon gain K_inf.
%
%  N. Omeoga, November 2026.
% =========================================================================
clear; close all

% ---------- the plant, eq. (4.34) ----------
A = [1 1;
     0 2];                  % eig(A) = {1, 2}: one mode is badly unstable
B = [0; 0.5];
C = [1 0];

% ---------- cost matrices, eq. (4.36) ----------
Q = C'*C;                   % = diag(1,0). ONLY SEMIDEFINITE - see note below
P = Q;                      % terminal cost equals stage cost here
R = 1;
x0 = [3; 0];

% ---------- sanity checks worth printing ----------
fprintf('eig(A)            = %s   (open-loop unstable)\n', mat2str(eig(A)',4));
fprintf('eig(Q)            = %s   (Q is only positive SEMIdefinite)\n', mat2str(eig(Q)',4));
fprintf('rank [C; CA]      = %d   (observable -> detectable, so A5 holds)\n', ...
        rank([C; C*A]));
fprintf('rank [B AB]       = %d   (reachable -> A4 holds)\n\n', rank([B A*B]));
% A1 FAILS here (Q not positive definite). The exercise is licensed by the
% relaxed conditions of 2.8 / 3.5 instead: Q >= 0 plus detectability of
% (A, Q^1/2). Q^1/2 = C, and [C; CA] has rank 2, so we are fine.

% ---------- the infinite-horizon benchmark ----------
Kinf = -dlqr(A, B, Q, R);   % minus: handbook uses u = Kx, MATLAB uses u = -Kx
fprintf('Kinf = [%8.4f %8.4f],  |eig(A+B*Kinf)| = %.4f\n\n', ...
        Kinf(1), Kinf(2), max(abs(eig(A+B*Kinf))));

% ---------- sweep the horizon ----------
Nlist = [1 2 3 4 5 6 7 8 10 15 20 30];
nk    = 30;

fprintf('  N        K_N                |eig|max    ||K_N-Kinf||   x(30)\n');
for N = Nlist
    Ks = myrde(A, B, Q, R, P, N);
    KN = Ks{1,N};                    % the LAST gain is the one applied
    cl = A + B*KN;                   % closed loop under u = KN*x
    x  = x0;
    for k = 1:nk, x = cl*x; end
    fprintf('%3d   [%8.4f %8.4f]    %7.4f    %9.3e   [%9.3f %9.3f]\n', ...
            N, KN(1), KN(2), max(abs(eig(cl))), norm(KN-Kinf), x(1), x(2));
end

% ---------- figure ----------
fig = figure('Position',[100 100 950 380],'Color','w');
% MATLAB R2026a applies the desktop's dark theme to new figures, which
% bakes a black background and grey text into exported PDFs. Force the
% light theme so the figure is legible on a printed page. The try/catch
% keeps this working on releases that predate the theme function.
try, theme(fig,'light'); catch, end


% --- left: closed-loop output for several horizons ---
subplot(1,2,1); hold on; grid on
for N = [2 3 4 7 10 20]
    Ks = myrde(A,B,Q,R,P,N);  KN = Ks{1,N};
    x = x0;  ys = zeros(1,nk+1);
    for k = 1:nk+1
        ys(k) = C*x;  x = (A+B*KN)*x;
    end
    if N == 2
        plot(0:nk, ys, ':', 'LineWidth',1.5, 'DisplayName','N=2 (unstable)');
    else
        plot(0:nk, ys, '-', 'LineWidth',1.5, 'DisplayName',sprintf('N=%d',N));
    end
end
x = x0;  ys = zeros(1,nk+1);
for k = 1:nk+1, ys(k) = C*x;  x = (A+B*Kinf)*x; end
plot(0:nk, ys, 'k--', 'LineWidth',2, 'DisplayName','N = \infty');
xlabel('k'); ylabel('y(k)'); ylim([-1.5 3.5])
% The N=2 trace diverges and would otherwise set the axis limits so that
% every stable trace is squashed into a flat line. The axes are therefore
% clipped on purpose, and the clipping is stated on the figure so that a
% reader does not mistake a truncated trace for a bounded one.
text(nk, -1.5+0.12, 'N=2 continues off-scale (diverging)', ...
     'FontSize',7.5, 'HorizontalAlignment','right', ...
     'VerticalAlignment','bottom', 'Color',[0.55 0.10 0.10]);
title('Response: N=2 diverges, N \geq 3 stable')
legend('Location','northeast','FontSize',8)

% --- right: how fast K_N approaches K_inf ---
subplot(1,2,2)
Ns = 1:30;  err = zeros(size(Ns));
for i = 1:numel(Ns)
    Ks = myrde(A,B,Q,R,P,Ns(i));
    err(i) = norm(Ks{1,Ns(i)} - Kinf);
end
semilogy(Ns, err, 'o-', 'LineWidth',1.4, 'MarkerSize',4); grid on
xlabel('horizon N'); ylabel('||K_N - K_{\infty}||')
title('Convergence to the infinite-horizon gain')

sgtitle('Computer Exercise 4.1: receding-horizon LQR','FontSize',11)
if ~exist('figures','dir'), mkdir figures; end
exportgraphics(fig, fullfile('figures','ce41_rhlqr.pdf'), 'ContentType','vector');
exportgraphics(fig, fullfile('figures','ce41_rhlqr.png'), 'Resolution',300);

%% ========================================================================
%  Computer Exercise 3.1 -- Exploring the RDE and DARE with MATLAB
%
%  Produces: ce31_rde.pdf,  myrde.m is the deliverable
%
%  Three things to show:
%    1. myrde implements Algorithm 3.1 and returns K_1 ... K_N
%    2. it converges to dlqr's answer from ANY Pi_0 = P >= 0
%    3. if you start AT the DARE solution, nothing moves -- it is a fixed point
%
%  N. Omeoga, November 2026.
% =========================================================================
clear; close all

% ---------- the test system ----------
A = [1 1; 0 1];
B = [0; 1];
Q = eye(2);
R = 1;

% ---------- the DARE benchmark ----------
% NOTE the sign: MATLAB returns the gain for u = -Kx, the module uses u = Kx.
[Kml, Piinf] = dlqr(A, B, Q, R);
Kinf = -Kml;

fprintf('Pi_inf (from dlqr) =\n');  disp(Piinf)
fprintf('Kinf = [%8.4f %8.4f]\n\n', Kinf(1), Kinf(2));

% ---------- 2. convergence from several admissible Pi_0 ----------
starts = { 'P = 0',           zeros(2);
           'P = I',           eye(2);
           'P = 10I',         10*eye(2);
           'P = diag(100,0)', diag([100 0]);
           'P = \Pi_{\infty}',  Piinf };

fprintf('||K_N - Kinf|| as the recursion runs:\n');
fprintf('%-18s', 'Pi_0');  fprintf('N=%-10d', [1 3 5 10 20 40]);  fprintf('\n');
for s = 1:size(starts,1)
    Ks = myrde(A, B, Q, R, starts{s,2}, 40);
    fprintf('%-18s', starts{s,1});
    for N = [1 3 5 10 20 40]
        fprintf('%-12.2e', norm(Ks{1,N} - Kinf));
    end
    fprintf('\n');
end

% ---------- 3. the fixed-point question ----------
% "What happens if you initialize with Pi_0 = P = Pi_inf?"
% Pi_inf satisfies the DARE, which IS the RDE with the subscripts collapsed.
% So feeding it in returns it unchanged, and EVERY gain is Kinf from the
% first iteration. The time-varying law collapses to the time-invariant one.
fprintf('\nStarting at Pi_0 = Pi_inf:\n');
Ks = myrde(A, B, Q, R, Piinf, 4);
for i = 1:4
    fprintf('  K%d = [%8.4f %8.4f]   ||K%d - Kinf|| = %.2e\n', ...
            i, Ks{1,i}(1), Ks{1,i}(2), i, norm(Ks{1,i} - Kinf));
end

% ---------- figure ----------
fig = figure('Position',[100 100 620 400],'Color','w'); hold on; grid on
% MATLAB R2026a applies the desktop's dark theme to new figures, which
% bakes a black background and grey text into exported PDFs. Force the
% light theme so the figure is legible on a printed page. The try/catch
% keeps this working on releases that predate the theme function.
try, theme(fig,'light'); catch, end

mk = {'o-','s-','^-','v-','*-'};
for s = 1:size(starts,1)
    Ks = myrde(A, B, Q, R, starts{s,2}, 25);
    e = zeros(1,25);
    for N = 1:25, e(N) = max(norm(Ks{1,N} - Kinf), 1e-17); end
    semilogy(1:25, e, mk{s}, 'LineWidth',1.3, 'MarkerSize',4, ...
             'DisplayName', starts{s,1});
end
set(gca,'YScale','log'); ylim([1e-17 1e1])
% HandleVisibility off keeps this reference line out of the legend, where it
% otherwise appeared as a meaningless 'data1' entry.
yline(1e-15,'k:','machine precision','FontSize',7, ...
      'LabelHorizontalAlignment','right','HandleVisibility','off');
xlabel('iteration N'); ylabel('||K_N - K_{\infty}||')
% MATLAB's default 'tex' interpreter does not know \succeq, so the raw
% markup was printed verbatim. The latex interpreter does know it.
title('CE 3.1: the RDE converges from any $\Pi_0 \succeq 0$', ...
      'Interpreter','latex','FontWeight','bold')
legend('Location','northeast','FontSize',8)
if ~exist('figures','dir'), mkdir figures; end
exportgraphics(fig, fullfile('figures','ce31_rde.pdf'), 'ContentType','vector');
exportgraphics(fig, fullfile('figures','ce31_rde.png'), 'Resolution',300);

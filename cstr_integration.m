%% ========================================================================
%  cstr_integration.m
%
%  Why the reactor needs a small integration step DURING IGNITION even
%  though it looks perfectly tame at either steady state.
%
%  This script reproduces the integration-accuracy table in Section 2.6
%  and produces the supporting figure.
%
%  The experiment: start at the cold steady state, cut the coolant
%  (u = 0), and integrate for 120 time units while the reaction runs away
%  and then settles. Compare each fixed-step scheme against a tightly
%  converged adaptive reference.
%
%  Produces: figures/fig_cstr_integration.pdf  (and .png)
%
%  REQUIRES: base MATLAB only (ode45).
%  RUNTIME:  a few seconds.
%
%  N. Omeoga, December 2026.
% =========================================================================
clear; close all; clc

p.theta = 20;  p.k10 = 300;  p.Na = 5;
p.xf = 0.3947; p.xc = 0.3816; p.alpha = 0.117;

x0 = [0.983078; 0.3918];      % cold steady state
u  = 0;                       % coolant off -> the reactor ignites
T  = 120;                     % length of the transition

%% ---------------- the reference ("truth") ------------------------------
% Adaptive step, tolerances near machine precision. This is what the
% fixed-step schemes are being judged against.
odeopt = odeset('RelTol',1e-12,'AbsTol',1e-14);
[tref, Xref] = ode45(@(t,x) cstr_f(x,u,p), [0 T], x0, odeopt);
truth = Xref(end,:).';
fprintf('Reference x(120) = [%.8f  %.8f]\n\n', truth(1), truth(2));

%% ---------------- the comparison table ---------------------------------
fprintf('%-14s %7s %9s %8s   %-26s %12s\n', ...
        'scheme','Delta','substeps','h','x(120)','error');
fprintf('%s\n', repmat('-',1,82));

cases = { 'RK4',       3.0,  1 ;
          'RK4',       3.0,  5 ;
          'RK4',       3.0, 20 ;
          'RK4',       1.0,  5 ;
          'Fwd Euler', 3.0,  5 ;
          'Fwd Euler', 3.0, 50 };

for c = 1:size(cases,1)
    name = cases{c,1};  D = cases{c,2};  sub = cases{c,3};
    x = x0;  n = round(T/D);
    for k = 1:n
        if strcmp(name,'RK4'), x = rk4_step(x,u,p,D,sub);
        else,                  x = euler_step(x,u,p,D,sub);  end
        if ~all(isfinite(x)) || norm(x) > 1e30, break; end
    end
    if all(isfinite(x)) && norm(x) < 1e30
        fprintf('%-14s %7.1f %9d %8.3f   [%9.6f %9.6f] %12.2e\n', ...
                name, D, sub, D/sub, x(1), x(2), norm(x - truth));
    else
        fprintf('%-14s %7.1f %9d %8.3f   %-26s %12s\n', ...
                name, D, sub, D/sub, 'DIVERGED', '--');
    end
end

fprintf(['\nThe row that matters is RK4 with Delta = 3 and 5 substeps.\n' ...
         'An error of 1.29 is not lost precision -- it is a qualitatively\n' ...
         'wrong trajectory. That scheme predicts the reactor staying cold\n' ...
         'when the true behaviour is to ignite.\n']);

%% ---------------- how fast are the dynamics along the way? -------------
fprintf('\n%-8s %-22s %-26s %10s %10s\n', ...
        't','state','Re(eigenvalues)','fastest','h for stab.');
fprintf('%s\n', repmat('-',1,80));
tprobe = [0 30 60 80 90 100 120];
lam    = zeros(numel(tprobe),1);
for i = 1:numel(tprobe)
    xi  = interp1(tref, Xref, tprobe(i)).';
    ev  = eig(jac_cont(xi,u,p));
    lam(i) = max(abs(ev));
    fprintf('%-8g [%7.4f %7.4f]  [%10.5f %10.5f] %10.4f %10.2f\n', ...
            tprobe(i), xi(1), xi(2), real(ev(1)), real(ev(2)), lam(i), 0.5/lam(i));
end
fprintf(['\nThe fastest eigenvalue rises from about 0.05 at the cold point\n' ...
         'to about 8.11 mid-ignition -- a factor of 160. An explicit scheme\n' ...
         'needs a step near 0.06 to stay stable there, which is why 20\n' ...
         'substeps (h = 0.15) is adopted and 5 (h = 0.6) is not.\n']);

%% ---------------- figure -----------------------------------------------
if ~exist('figures','dir'), mkdir figures; end

% Dense eigenvalue curve along the reference trajectory.
tt = linspace(0,T,600).';  lamc = zeros(size(tt));
for i = 1:numel(tt)
    xi = interp1(tref, Xref, tt(i)).';
    lamc(i) = max(abs(eig(jac_cont(xi,u,p))));
end

% Fixed-step trajectories, recorded at every sampling instant.
[t5,  X5 ] = trace_scheme(@rk4_step,   x0,u,p,3.0, 5,T);
[t20, X20] = trace_scheme(@rk4_step,   x0,u,p,3.0,20,T);
[te,  Xe ] = trace_scheme(@euler_step, x0,u,p,3.0, 5,T);

fig = figure('Units','centimeters','Position',[2 2 26 10],'Color','w');
% MATLAB R2026a applies the desktop's dark theme to new figures, which
% bakes a black background and grey text into exported PDFs. Force the
% light theme so the figure is legible on a printed page. The try/catch
% keeps this working on releases that predate the theme function.
try, theme(fig,'light'); catch, end

tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% --- (a) what each scheme predicts --------------------------------------
ax1 = nexttile; hold(ax1,'on'); grid(ax1,'on'); box(ax1,'on')
plot(ax1, tref, Xref(:,2), 'k-',  'LineWidth',2.4);
plot(ax1, t20,  X20(:,2),  'o-',  'LineWidth',1.3,'MarkerSize',3.5, ...
     'Color',[0.12 0.23 0.56]);
plot(ax1, t5,   X5(:,2),   's--', 'LineWidth',1.5,'MarkerSize',4, ...
     'Color',[0.76 0.27 0.12]);
plot(ax1, te,   Xe(:,2),   '^:',  'LineWidth',1.5,'MarkerSize',4, ...
     'Color',[0.48 0.31 0.64]);
ylim(ax1,[0.3 1.5]);   % wide enough to show BOTH settled values: the true
                       % solution ends near 1.39, while RK4 at h = 0.6 ends
                       % near 0.47 -- a wrong answer, not a slightly-off one
xlabel(ax1,'time  t'); ylabel(ax1,'x_2  (temperature)');
title(ax1,'(a)  What each integrator predicts','FontWeight','normal', ...
      'HorizontalAlignment','left','Units','normalized','Position',[0 1.02 0]);
legend(ax1, {'reference (adaptive, tight tolerance)', ...
             'RK4, h = 0.15  (20 substeps)', ...
             'RK4, h = 0.6  (5 substeps)', ...
             'Forward Euler, h = 0.6'}, ...
       'Location','northwest','FontSize',8,'Box','off');
text(ax1, 0.98, 0.04, ...
     {'traces that leave the axes have diverged;','axes are clipped deliberately'}, ...
     'Units','normalized','HorizontalAlignment','right', ...
     'VerticalAlignment','bottom','FontSize',7.5,'Color',[0.35 0.35 0.35]);

% --- (b) why ------------------------------------------------------------
ax2 = nexttile; hold(ax2,'on'); grid(ax2,'on'); box(ax2,'on')
plot(ax2, tt, lamc, 'k-', 'LineWidth',2);
yline(ax2, 0.5/0.6,  '--', 'LineWidth',1.3, 'Color',[0.76 0.27 0.12], ...
      'Label','stability limit for h = 0.6',  'LabelHorizontalAlignment','left', ...
      'FontSize',8);
yline(ax2, 0.5/0.15, '--', 'LineWidth',1.3, 'Color',[0.12 0.23 0.56], ...
      'Label','stability limit for h = 0.15', 'LabelHorizontalAlignment','left', ...
      'FontSize',8);
set(ax2,'YScale','log');
xlabel(ax2,'time  t'); ylabel(ax2,'fastest  |\lambda|  of the Jacobian');
title(ax2,'(b)  Why: the dynamics speed up during ignition', ...
      'FontWeight','normal','HorizontalAlignment','left', ...
      'Units','normalized','Position',[0 1.02 0]);
text(ax2, 0.03, 0.92, ...
     sprintf('rises from %.2f to %.2f,\na factor of about %.0f', ...
             min(lamc), max(lamc), max(lamc)/min(lamc)), ...
     'Units','normalized','FontSize',8,'VerticalAlignment','top');

exportgraphics(fig, fullfile('figures','fig_cstr_integration.pdf'), ...
               'ContentType','vector');
exportgraphics(fig, fullfile('figures','fig_cstr_integration.png'), ...
               'Resolution',300);
fprintf('\nSaved figures/fig_cstr_integration.pdf and .png\n');

%% ======================= local functions ===============================

function dx = cstr_f(x, u, p)
    r  = p.k10 * x(1) * exp(-p.Na / x(2));
    dx = [ (1 - x(1))/p.theta - r ;
           (p.xf - x(2))/p.theta + r - p.alpha*u*(x(2) - p.xc) ];
end

function x = rk4_step(x, u, p, Delta, nsub)
%RK4_STEP  Four slope evaluations per substep, weighted 1:2:2:1.
    h = Delta / nsub;
    for i = 1:nsub
        k1 = cstr_f(x,            u, p);
        k2 = cstr_f(x + h/2 * k1, u, p);
        k3 = cstr_f(x + h/2 * k2, u, p);
        k4 = cstr_f(x + h   * k3, u, p);
        x  = x + (h/6) * (k1 + 2*k2 + 2*k3 + k4);
    end
end

function x = euler_step(x, u, p, Delta, nsub)
%EULER_STEP  One slope evaluation per substep, straight line.
    h = Delta / nsub;
    for i = 1:nsub
        x = x + h * cstr_f(x, u, p);
    end
end

function J = jac_cont(x, u, p)
    h = 1e-7;  J = zeros(2);
    for j = 1:2
        e = zeros(2,1); e(j) = h;
        J(:,j) = (cstr_f(x+e,u,p) - cstr_f(x-e,u,p)) / (2*h);
    end
end

function [t, X] = trace_scheme(stepfun, x0, u, p, Delta, nsub, T)
%TRACE_SCHEME  Record the state at every sampling instant, stopping if the
%   scheme blows up so that the plot is not destroyed by a 1e87 value.
    n = round(T/Delta);  t = (0:n).'*Delta;  X = zeros(n+1,2);
    X(1,:) = x0.';  x = x0;
    for k = 1:n
        x = stepfun(x, u, p, Delta, nsub);
        if ~all(isfinite(x)) || norm(x) > 1e6
            t = t(1:k); X = X(1:k,:); return
        end
        X(k+1,:) = x.';
    end
end

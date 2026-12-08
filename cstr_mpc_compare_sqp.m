%% ========================================================================
%  cstr_mpc_compare.m
%
%  Closed-loop comparison of four controllers on the Hicks-Ray CSTR
%  (Example 3.20, Rawlings, Mayne & Diehl, 2nd ed.)
%
%  The task: drive the reactor from the COLD steady state to the UNSTABLE
%  target steady state, with the coolant flowrate limited to 0 <= u <= 2.
%
%  The four controllers, all with the same cost, horizon and plant:
%     1. Nonlinear MPC with terminal equality constraint x(k+N) = x_e
%     2. Nonlinear MPC with NO terminal constraint
%     3. Linear MPC on the linearisation at the target, terminal constraint
%     4. LQR on the same linearisation, input clipped to the limits
%
%  Produces: figures/fig_cstr_mpc_compare_sqp.pdf  (and .png)
%            results/cstr_mpc_compare_sqp.mat
%
%  REQUIRES: Optimization Toolbox (fmincon only -- fsolve is NOT needed)
%            Control System Toolbox (idare or dare)
%
%  RUNTIME WARNING
%  ---------------
%  Controller 1 is expensive. In the reference Python implementation it
%  averaged ~105 s per sampling instant, with the solves after ignition
%  taking several minutes each. Expect this script to run for 30-120
%  minutes depending on your machine. Set QUICK = true below for a short
%  smoke test (NS = 6) that checks everything works before committing to
%  the full run.
%
%  N. Omeoga, December 2026.
% =========================================================================
clear; close all; clc

QUICK = false;          % true  -> NS = 6, a few minutes, for testing
                        % false -> NS = 46, the full run used in the report

%% ---------------- reactor parameters -----------------------------------
% These are the Example 3.20 values. p is passed to every function so that
% there are no hidden globals.
p.theta = 20;           % residence time
p.k10   = 300;          % pre-exponential factor
p.Na    = 5;            % activation energy / (R * reference temperature)
p.xf    = 0.3947;       % feed temperature  (dimensionless)
p.xc    = 0.3816;       % coolant temperature (dimensionless)
p.alpha = 0.117;        % heat-transfer coefficient

Delta = 3;              % sampling period
nsub  = 20;             % RK4 substeps per sampling period -- see NOTE below
N     = 40;             % prediction horizon (steps)
Q     = eye(2);         % state weight
R     = 1;              % input weight
umin  = 0;  umax = 2;   % input constraints

if QUICK, NS = 6; else, NS = 46; end     % closed-loop simulation length

% NOTE on nsub. Twenty substeps is not arbitrary. The reactor is stiff
% DURING IGNITION even though it is not stiff at either steady state: the
% fastest eigenvalue rises from 0.05 at the cold point to 8.11 mid-ignition.
% With 5 substeps (h = 0.6) RK4 accumulates an error of 1.29 over a
% 120-unit transition, which is not lost precision but a qualitatively
% wrong trajectory -- it predicts no ignition at all. Run
% cstr_integration.m to reproduce that table.

%% ---------------- steady states ----------------------------------------
% Each operating point is an equilibrium for one particular constant
% coolant flowrate. We solve for the state AND the flowrate together,
% pinning the temperature to the published value to select which of the
% three equilibria we land on.
% NOTE. fsolve is not installed on this machine (the Optimization Toolbox
% is licensed and fmincon is present, but fsolve is absent), so the
% equilibrium solve below uses a hand-written Newton iteration instead.
% It is checked against the published values printed underneath.
[xs, us] = refine_ss([0.9831; 0.3918], p);   % cold start
[xe, ve] = refine_ss([0.2632; 0.6519], p);   % unstable target

fprintf('--- steady states --------------------------------------------\n');
fprintf('start  x = [%.6f %.6f]   u = %.6f\n', xs(1), xs(2), us);
fprintf('target x = [%.6f %.6f]   u = %.6f\n', xe(1), xe(2), ve);
fprintf('   (expect start [0.983078 0.391800] u = 0.830467)\n');
fprintf('   (expect target [0.263156 0.651900] u = 0.758327)\n');

% Continuous-time character of each point, for the report's table.
Jc_s = jac_cont(xs, us, p);   Jc_e = jac_cont(xe, ve, p);
fprintf('start  eigenvalues: %s\n', mat2str(round(eig(Jc_s).',4)));
fprintf('target eigenvalues: %s   <- unstable spiral\n', mat2str(round(eig(Jc_e).',4)));

%% ---------------- discrete linearisation at the TARGET -----------------
% Both linear controllers are built here, at the target. That choice is
% the whole point of the comparison: it is the natural thing to do, and
% it is what makes them fail, because the starting point is 0.72 away in
% concentration -- far outside where this model describes the plant.
[Ad, Bd] = dlin(xe, ve, p, Delta, nsub);
fprintf('\n--- linearisation at target ----------------------------------\n');
fprintf('max |eig(Ad)| = %.4f   (expect 1.1701, i.e. unstable)\n', max(abs(eig(Ad))));

if exist('idare','file'), P = idare(Ad, Bd, Q, R);
else,                     P = dare (Ad, Bd, Q, R);  end
Klqr = -(R + Bd.'*P*Bd) \ (Bd.'*P*Ad);     % u - ve = Klqr*(x - xe)
fprintf('K_lqr = [%.6f %.6f]\n', Klqr(1), Klqr(2));

%% ---------------- the four closed-loop runs ----------------------------
res = struct();

fprintf('\n--- 1/4  nonlinear MPC, terminal constraint -------------------\n');
res.nmpc_term = run_mpc(false, true,  'NMPC-term', ...
                        xs, xe, ve, p, Delta, nsub, N, NS, Q, R, umin, umax, Ad, Bd);

fprintf('\n--- 2/4  nonlinear MPC, no terminal constraint ----------------\n');
res.nmpc_free = run_mpc(false, false, 'NMPC-free', ...
                        xs, xe, ve, p, Delta, nsub, N, NS, Q, R, umin, umax, Ad, Bd);

fprintf('\n--- 3/4  linear MPC, terminal constraint ----------------------\n');
res.lmpc_term = run_mpc(true,  true,  'LMPC-term', ...
                        xs, xe, ve, p, Delta, nsub, N, NS, Q, R, umin, umax, Ad, Bd);

fprintf('\n--- 4/4  LQR, input clipped -----------------------------------\n');
x = xs;  X = x.';  U = [];
for k = 1:NS
    u = min(max(ve + Klqr*(x - xe), umin), umax);
    U(end+1,1) = u;                                       %#ok<SAGROW>
    x = rk4_step(x, u, p, Delta, nsub);
    X(end+1,:) = x.';                                     %#ok<SAGROW>
end
res.lqr = struct('X',X,'U',U,'nIterLimit',0,'meanSolve',0);
fprintf('LQR        final x = [%.4f %.4f]  |err| = %.4f  u in [%.3f %.3f]\n', ...
        X(end,1), X(end,2), norm(X(end,:).'-xe), min(U), max(U));

%% ---------------- summary table ----------------------------------------
fprintf('\n=== SUMMARY ===================================================\n');
fprintf('%-28s %-20s %10s %10s %12s\n', ...
        'Controller','Final state','|error|','u range','mean solve');
names  = {'NMPC, terminal constraint','NMPC, no terminal constraint', ...
          'Linear MPC, terminal','LQR, saturated'};
fields = {'nmpc_term','nmpc_free','lmpc_term','lqr'};
for i = 1:4
    r = res.(fields{i});
    fprintf('%-28s (%6.3f,%6.3f) %10.4f  %5.3f-%5.3f %9.1f s\n', ...
            names{i}, r.X(end,1), r.X(end,2), norm(r.X(end,:).'-xe), ...
            min(r.U), max(r.U), r.meanSolve);
end
fprintf('\nReference values from the verified Python run (NS = 46):\n');
fprintf('  NMPC+terminal  (0.267, 0.648)  err 0.005   u 0.000-0.941\n');
fprintf('  NMPC no term.  (0.983, 0.393)  err 0.765   u 0.751 only\n');
fprintf('  Linear MPC     (0.983, 0.391)  err 0.766   u 0.879-0.882\n');
fprintf('  LQR            (0.983, 0.391)  err 0.766   u 0.880-0.883\n');

%% ---------------- figure -----------------------------------------------
if ~exist('figures','dir'), mkdir figures; end
if ~exist('results','dir'), mkdir results; end
save(fullfile('results','cstr_mpc_compare_sqp.mat'), ...
     'res','xs','xe','ve','Delta','N','NS','Q','R','Ad','Bd','Klqr','p');

cols = [0.12 0.23 0.56;    % NMPC + terminal   (dark blue)
        0.76 0.27 0.12;    % NMPC free         (orange-red)
        0.11 0.48 0.35;    % LMPC              (green)
        0.48 0.31 0.64];   % LQR               (purple)
sty  = {'-','--','-.',':'};
lw   = [2.0 1.6 1.6 1.6];

fig = figure('Units','centimeters','Position',[2 2 26 18],'Color','w');
try, theme(fig,'light'); catch, end   % R2026a bakes the desktop theme into exports
tl  = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

% --- (a) concentration --------------------------------------------------
ax1 = nexttile; hold(ax1,'on'); grid(ax1,'on'); box(ax1,'on')
for i = 1:4
    r = res.(fields{i});  t = (0:size(r.X,1)-1)*Delta;
    plot(ax1, t, r.X(:,1), sty{i}, 'Color',cols(i,:), 'LineWidth',lw(i));
end
yline(ax1, xe(1), 'k-', 'LineWidth',0.8, 'Alpha',0.6);
tmax = NS*Delta;                       % for placing the axis annotations
text(ax1, 0.60*tmax, xe(1), ' target x_{1e}', ...
     'VerticalAlignment','bottom','FontSize',8);
xlabel(ax1,'time  t'); ylabel(ax1,'x_1  (concentration)');
title(ax1,'(a)  Reactant concentration','FontWeight','normal', ...
      'HorizontalAlignment','left','Units','normalized','Position',[0 1.02 0]);

% --- (b) temperature ----------------------------------------------------
ax2 = nexttile; hold(ax2,'on'); grid(ax2,'on'); box(ax2,'on')
for i = 1:4
    r = res.(fields{i});  t = (0:size(r.X,1)-1)*Delta;
    plot(ax2, t, r.X(:,2), sty{i}, 'Color',cols(i,:), 'LineWidth',lw(i));
end
yline(ax2, xe(2), 'k-', 'LineWidth',0.8, 'Alpha',0.6);
text(ax2, 0.60*tmax, xe(2), ' target x_{2e}', ...
     'VerticalAlignment','bottom','FontSize',8);
xlabel(ax2,'time  t'); ylabel(ax2,'x_2  (temperature)');
title(ax2,'(b)  Reactor temperature','FontWeight','normal', ...
      'HorizontalAlignment','left','Units','normalized','Position',[0 1.02 0]);

% --- (c) input ----------------------------------------------------------
% Drawn as a staircase because the input is held constant across each
% sampling period -- that is what the controller actually applies.
ax3 = nexttile; hold(ax3,'on'); grid(ax3,'on'); box(ax3,'on')
yline(ax3, umin, 'r-', 'LineWidth',0.8, 'Alpha',0.5);
yline(ax3, umax, 'r-', 'LineWidth',0.8, 'Alpha',0.5);
for i = 1:4
    r = res.(fields{i});  tu = (0:numel(r.U)-1)*Delta;
    stairs(ax3, tu, r.U, sty{i}, 'Color',cols(i,:), 'LineWidth',lw(i));
end
yline(ax3, ve, 'k-', 'LineWidth',0.8, 'Alpha',0.6);
text(ax3, 0.01*tmax, ve, ' v_e', 'VerticalAlignment','bottom','FontSize',8);
text(ax3, 0.30*tmax, umax, 'input limits  0 \leq u \leq 2', ...
     'VerticalAlignment','bottom','FontSize',8,'Color','r');
ylim(ax3,[-0.15 2.15]);
xlabel(ax3,'time  t'); ylabel(ax3,'u  (coolant flowrate)');
title(ax3,'(c)  Control input','FontWeight','normal', ...
      'HorizontalAlignment','left','Units','normalized','Position',[0 1.02 0]);

% --- (d) state space ----------------------------------------------------
ax4 = nexttile; hold(ax4,'on'); grid(ax4,'on'); box(ax4,'on')
for i = 1:4
    r = res.(fields{i});
    plot(ax4, r.X(:,1), r.X(:,2), sty{i}, 'Color',cols(i,:), 'LineWidth',lw(i));
end
plot(ax4, xs(1), xs(2), 'ko', 'MarkerSize',6, 'MarkerFaceColor','k');
text(ax4, xs(1), xs(2), {'  cold steady','  state (start)'}, ...
     'FontSize',8,'VerticalAlignment','top','HorizontalAlignment','right');
plot(ax4, xe(1), xe(2), 'kp', 'MarkerSize',13, 'MarkerFaceColor','k');
text(ax4, xe(1)-0.025, xe(2)-0.055, 'unstable target', ...
     'FontSize',8,'HorizontalAlignment','center');
xlabel(ax4,'x_1'); ylabel(ax4,'x_2');
title(ax4,'(d)  State-space trajectory','FontWeight','normal', ...
      'HorizontalAlignment','left','Units','normalized','Position',[0 1.02 0]);

lg = legend(ax1, {'NMPC, terminal constraint','NMPC, no terminal constraint', ...
                  'Linear MPC, terminal constraint','LQR (saturated)'}, ...
            'Orientation','horizontal','NumColumns',2,'FontSize',9);
lg.Layout.Tile = 'south';  lg.Box = 'off';

exportgraphics(fig, fullfile('figures','fig_cstr_mpc_compare_sqp.pdf'), ...
               'ContentType','vector');
exportgraphics(fig, fullfile('figures','fig_cstr_mpc_compare_sqp.png'), ...
               'Resolution',300);
fprintf('\nSaved figures/fig_cstr_mpc_compare_sqp.pdf and .png\n');

%% ======================= local functions ===============================

function dx = cstr_f(x, u, p)
%CSTR_F  Continuous-time reactor dynamics.
%   x(1) = reactant concentration, x(2) = reactor temperature,
%   u    = coolant flowrate.
    r  = p.k10 * x(1) * exp(-p.Na / x(2));          % reaction rate
    dx = [ (1 - x(1))/p.theta - r ;
           (p.xf - x(2))/p.theta + r - p.alpha*u*(x(2) - p.xc) ];
end

function x = rk4_step(x, u, p, Delta, nsub)
%RK4_STEP  Advance one sampling period by nsub Runge-Kutta 4 substeps.
%   Classical RK4: each substep evaluates the slope four times (once at the
%   start, twice at the midpoint, once at the end) and advances using a
%   weighted average of those four slopes.
    h = Delta / nsub;
    for i = 1:nsub
        k1 = cstr_f(x,            u, p);
        k2 = cstr_f(x + h/2 * k1, u, p);
        k3 = cstr_f(x + h/2 * k2, u, p);
        k4 = cstr_f(x + h   * k3, u, p);
        x  = x + (h/6) * (k1 + 2*k2 + 2*k3 + k4);
    end
end

function [xe, ue] = refine_ss(guess, p)
%REFINE_SS  Solve for an exact equilibrium near GUESS, by Newton's method.
%   Three unknowns (x1, x2, u), three equations: the two steady-state
%   conditions plus a pin on the temperature, which selects which of the
%   reactor's three equilibria we converge to.
%
%   This matters. The published point quoted to four decimal places leaves
%   residuals of about 1e-6, and because the target is UNSTABLE those
%   residuals grow during simulation and would later look like a
%   controller fault.
%
%   Written out by hand rather than calling fsolve, which is not installed
%   here. Newton on three unknowns from a good starting guess converges in
%   a handful of iterations, so nothing is lost.
    u0 = ((p.xf - guess(2))/p.theta + p.k10*guess(1)*exp(-p.Na/guess(2))) ...
         / (p.alpha * (guess(2) - p.xc));
    F  = @(z) [ cstr_f(z(1:2), z(3), p) ; z(2) - guess(2) ];
    z  = [guess; u0];
    for it = 1:60
        Fz = F(z);
        if norm(Fz) < 1e-14, break; end
        J = zeros(3);                       % numerical Jacobian
        for j = 1:3
            h = 1e-7 * max(1, abs(z(j)));
            e = zeros(3,1); e(j) = h;
            J(:,j) = (F(z+e) - F(z-e)) / (2*h);
        end
        dz = -(J \ Fz);
        % Damp the step if it would overshoot wildly; the reaction term is
        % exponential in temperature, so an undamped Newton step from a
        % poor guess can leave the physical region entirely.
        if norm(dz) > 0.5, dz = 0.5 * dz / norm(dz); end
        z = z + dz;
    end
    if norm(F(z)) > 1e-10
        warning('refine_ss: residual %.2e -- equilibrium not fully converged', ...
                norm(F(z)));
    end
    xe = z(1:2);  ue = z(3);
end

function J = jac_cont(x, u, p)
%JAC_CONT  Continuous-time Jacobian by central differences.
    h = 1e-7;  J = zeros(2);
    for j = 1:2
        e = zeros(2,1); e(j) = h;
        J(:,j) = (cstr_f(x+e,u,p) - cstr_f(x-e,u,p)) / (2*h);
    end
end

function [Ad, Bd] = dlin(xe, ue, p, Delta, nsub)
%DLIN  Linearise the DISCRETE-time map (not the continuous one).
%   Differentiating the integrator itself keeps the linear model
%   consistent with the nonlinear simulation, which matters when the
%   two are being compared directly.
    h = 1e-6;  Ad = zeros(2);
    for j = 1:2
        e = zeros(2,1); e(j) = h;
        Ad(:,j) = (rk4_step(xe+e,ue,p,Delta,nsub) ...
                 - rk4_step(xe-e,ue,p,Delta,nsub)) / (2*h);
    end
    Bd = (rk4_step(xe,ue+h,p,Delta,nsub) ...
        - rk4_step(xe,ue-h,p,Delta,nsub)) / (2*h);
end

function tr = rollout(useq, x0, useLinear, xe, ve, p, Delta, nsub, Ad, Bd)
%ROLLOUT  Predict the state trajectory under an input sequence.
%   useLinear = false -> the true nonlinear reactor
%   useLinear = true  -> the linearisation at the target, in deviation
%                        coordinates, converted back to absolute states
    n  = numel(useq);  tr = zeros(n,2);
    if useLinear
        z = x0 - xe;
        for i = 1:n
            z = Ad*z + Bd*(useq(i) - ve);
            tr(i,:) = (z + xe).';
        end
    else
        x = x0;
        for i = 1:n
            x = rk4_step(x, useq(i), p, Delta, nsub);
            tr(i,:) = x.';
        end
    end
end

function out = run_mpc(useLinear, terminal, label, xs, xe, ve, p, Delta, ...
                       nsub, N, NS, Q, R, umin, umax, Ad, Bd)
%RUN_MPC  Closed-loop receding-horizon simulation.
%   At each sampling instant: solve the finite-horizon optimal control
%   problem from the CURRENT measured state, apply only the first input,
%   advance the true nonlinear plant by one period, and repeat. That
%   discard-all-but-the-first step is what makes it MPC rather than
%   open-loop optimal control.
    % SOLVER NOTE. The obvious settings do not work here, and the way they
    % fail is worth recording. With 'sqp' and default tolerances fmincon
    % returns exitflag 2 (step smaller than StepTolerance) on the very
    % first solve and hands back essentially the initial guess, so the
    % terminal constraint is never enforced and the controller sits at the
    % cold steady state looking exactly like the unconstrained one. Three
    % changes fix it:
    %   - interior-point rather than sqp: it tolerates a starting guess
    %     that badly violates the terminal constraint, which the initial
    %     guess necessarily does before ignition;
    %   - a larger finite-difference step: the default (~1e-8 relative) is
    %     swamped by noise when the prediction passes through ignition,
    %     where the dynamics are ~160x faster than at the operating point;
    %   - a much tighter StepTolerance, so small-but-real progress is not
    %     mistaken for convergence.
    opts = optimoptions('fmincon','Algorithm','sqp','Display','off', ...
                        'MaxIterations',500,'OptimalityTolerance',1e-8, ...
                        'ConstraintTolerance',1e-8,'StepTolerance',1e-12, ...
                        'FiniteDifferenceStepSize',1e-6, ...
                        'MaxFunctionEvaluations',2e5);

    % First guess. Holding the input at its target value keeps the reactor
    % cold, which is about as far from satisfying x(k+N) = x_e as a guess
    % can be. Starting instead from the open-loop ignition profile -- cut
    % the coolant, then restore it -- puts the solver near the feasible set
    % from the outset. Warm-starting a nonlinear MPC problem from a
    % physically sensible trajectory is standard practice, not a fudge, and
    % Section 2.5 of the report is precisely about why it is needed.
    nOff  = min(30, N);
    guess = [zeros(nOff,1); ve*ones(N-nOff,1)];

    x = xs;  X = x.';  U = [];
    nIterLimit = 0;  times = zeros(NS,1);

    for k = 1:NS
        cost = @(uu) stage_cost(uu, x, useLinear, xe, ve, p, Delta, nsub, ...
                                Ad, Bd, Q, R, N);
        if terminal
            nlc = @(uu) term_con(uu, x, useLinear, xe, ve, p, Delta, nsub, Ad, Bd);
        else
            nlc = [];
        end
        t0 = tic;
        [usol, ~, flag] = fmincon(cost, guess, [],[],[],[], ...
                                  umin*ones(N,1), umax*ones(N,1), nlc, opts);
        times(k) = toc(t0);
        % exitflag 1 = converged; 2 = step below tolerance; 0 = iteration
        % limit; negative = failure. Anything that is not 1 means the input
        % applied is not a converged optimum, and the report says so.
        if flag ~= 1, nIterLimit = nIterLimit + 1; end

        u0 = min(max(usol(1), umin), umax);
        U(end+1,1) = u0;                                  %#ok<SAGROW>
        x = rk4_step(x, u0, p, Delta, nsub);              % the TRUE plant
        X(end+1,:) = x.';                                 %#ok<SAGROW>
        guess = [usol(2:end); usol(end)];                 % warm start

        fprintf('  %s k=%2d  u=%.4f  x=[%.5f %.5f]  flag=%d  %.1fs\n', ...
                label, k-1, u0, x(1), x(2), flag, times(k));
    end

    out = struct('X',X,'U',U,'nIterLimit',nIterLimit,'meanSolve',mean(times));
    fprintf('%s final x = [%.4f %.4f]  |err| = %.4f  non-converged solves %d/%d\n', ...
            label, X(end,1), X(end,2), norm(X(end,:).'-xe), nIterLimit, NS);
end

function [c, ceq] = term_con(useq, x0, useLinear, xe, ve, p, Delta, nsub, Ad, Bd)
%TERM_CON  Terminal equality constraint x(k+N) = x_e.
%   This is the single line that separates a controller which ignites the
%   reactor from one that sits still. Without it the optimiser finds a
%   LOCAL minimum -- doing nothing -- because the transient cost of
%   igniting exceeds the cost of staying put over a finite horizon.
%   Forcing the prediction to END at the target makes staying put
%   infeasible, so that local minimum is no longer available.
    c   = [];                                   % no inequality constraints
    tr  = rollout(useq, x0, useLinear, xe, ve, p, Delta, nsub, Ad, Bd);
    ceq = tr(end,:).' - xe;
end

function J = stage_cost(useq, x0, useLinear, xe, ve, p, Delta, nsub, ...
                        Ad, Bd, Q, R, N)
%STAGE_COST  Summed quadratic cost over the horizon.
    tr = rollout(useq, x0, useLinear, xe, ve, p, Delta, nsub, Ad, Bd);
    J  = 0;
    for i = 1:N
        d = tr(i,:).' - xe;
        J = J + d.'*Q*d + R*(useq(i) - ve)^2;
    end
end

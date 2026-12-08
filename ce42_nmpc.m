%% ========================================================================
%  Computer Exercise 4.2 -- A basic implementation of nonlinear MPC
%
%  Produces: ce42_nmpc.pdf
%  Requires: nothing beyond the Optimization Toolbox (fmincon)
%
%  This is the Section 4.6 code assembled into a working controller, then
%  driven through parts (a) to (e). The whole of Algorithm 4.1 is the inner
%  loop of nmpc_run() below: measure, solve, apply the first input, discard
%  the rest, repeat.
%
%  N. Omeoga, November 2026.
% =========================================================================
clear; close all

mu = 1;  T = 0.1;  umax = 3/4;  x0 = [3; 0];  Ns = 200;
dynamics = @(x,u) [x(1) + T*x(2); ...
                   x(2) + T*(mu*(1 - x(1)^2)*x(2) - x(1)) + T*u];
I = eye(2);

%% ---------- (a) baseline: does it stabilise? ----------
fprintf('(a) Q=P=I, R=0.01, N=10, umax=0.75\n');
[xa, ua] = nmpc_run(dynamics, I, 0.01, I, 10, umax, x0, Ns);
report('    baseline', xa, ua);

%% ---------- (b) make control expensive ----------
fprintf('\n(b) raising R with N=10\n');
for Rv = [1 10 1000]
    [xs, us] = nmpc_run(dynamics, I, Rv, I, 10, umax, x0, Ns);
    report(sprintf('    R=%-6g', Rv), xs, us);
end

%% ---------- (c) horizon length, with R=1 ----------
fprintf('\n(c) horizon length, R=1\n');
for N = [5 10 20]
    [xs, us] = nmpc_run(dynamics, I, 1, I, N, umax, x0, Ns);
    report(sprintf('    N=%-7d', N), xs, us);
end

%% ---------- (d) terminal cost rescues the short horizon ----------
fprintf('\n(d) R=1, N=5: raise the terminal cost\n');
[xd1,ud1] = nmpc_run(dynamics, I, 1, I,     5, umax, x0, Ns);
report('    P=I    ', xd1, ud1);
[xd2,ud2] = nmpc_run(dynamics, I, 1, 100*I, 5, umax, x0, Ns);
report('    P=100I ', xd2, ud2);

%% ---------- (e) change the actuator limit ----------
fprintf('\n(e) R=0.01, N=10, varying umax\n');
for um = [0.5 0.75 1.0]
    [xs, us] = nmpc_run(dynamics, I, 0.01, I, 10, um, x0, Ns);
    report(sprintf('    umax=%-4.2f', um), xs, us);
end

%% ---------- figure: phase plane ----------
% the uncontrolled plant, for reference: it runs to a limit cycle
xol = zeros(2, Ns+1);  xol(:,1) = x0;
for k = 1:Ns, xol(:,k+1) = dynamics(xol(:,k), 0); end

fig = figure('Position',[100 100 1250 400],'Color','w');
% MATLAB R2026a applies the desktop's dark theme to new figures, which
% bakes a black background and grey text into exported PDFs. Force the
% light theme so the figure is legible on a printed page. The try/catch
% keeps this working on releases that predate the theme function.
try, theme(fig,'light'); catch, end


subplot(1,3,1); hold on; grid on; axis equal
% Drawn thick, dashed and FIRST so the controlled traces lie on top of it
% without hiding it. Previously a controlled trace ran along the same
% path and erased it.
plot(xol(1,:), xol(2,:), '--', 'Color',[.45 .45 .45], 'LineWidth',2.6, ...
     'DisplayName','uncontrolled, u=0 (limit cycle)');
for Rv = [0.01 1 10 1000]
    [xs,~] = nmpc_run(dynamics, I, Rv, I, 10, umax, x0, Ns);
    plot(xs(1,:), xs(2,:), 'LineWidth',1.3, 'DisplayName',sprintf('R=%g',Rv));
end
markers(x0); title('(b) raising R: control gets too expensive')
legend('FontSize',7,'Location','southoutside','Box','off'); xlabel('x_1'); ylabel('x_2')

subplot(1,3,2); hold on; grid on; axis equal
for N = [5 10 20]
    [xs,~] = nmpc_run(dynamics, I, 1, I, N, umax, x0, Ns);
    plot(xs(1,:), xs(2,:), 'LineWidth',1.3, 'DisplayName',sprintf('R=1, N=%d',N));
end
[xs,~] = nmpc_run(dynamics, I, 1, 100*I, 5, umax, x0, Ns);
plot(xs(1,:), xs(2,:), '--', 'LineWidth',1.8, 'Color',[0 .6 0], ...
     'DisplayName','N=5, P=100I');
markers(x0); title('(c),(d) short horizon fails; P rescues it')
legend('FontSize',7,'Location','southoutside','Box','off'); xlabel('x_1'); ylabel('x_2')

subplot(1,3,3); hold on; grid on; axis equal
for um = [0.5 0.75 1.0]
    [xs,~] = nmpc_run(dynamics, I, 0.01, I, 10, um, x0, Ns);
    plot(xs(1,:), xs(2,:), 'LineWidth',1.3, 'DisplayName',sprintf('u_{max}=%g',um));
end
markers(x0); title('(e) actuator limit decides feasibility')
legend('FontSize',7,'Location','southoutside','Box','off'); xlabel('x_1'); ylabel('x_2')

sgtitle('Computer Exercise 4.2: nonlinear MPC on the Van der Pol oscillator','FontSize',11)
if ~exist('figures','dir'), mkdir figures; end
exportgraphics(fig, fullfile('figures','ce42_nmpc.pdf'), 'ContentType','vector');
exportgraphics(fig, fullfile('figures','ce42_nmpc.png'), 'Resolution',300);


%% ===================== local functions ==================================
function [xs, us] = nmpc_run(model, Q, R, P, N, umax, x0, Ns)
% ALGORITHM 4.1, literally. Each pass: measure, solve, apply first, discard.
    x  = x0;
    xs = zeros(2, Ns+1);   us = zeros(1, Ns);
    U  = zeros(N,1);                       % initial guess
    opts = optimoptions('fmincon','Display','off','Algorithm','sqp');
    for k = 1:Ns
        xs(:,k) = x;
        U = fmincon(@(U) cost_function(U, x, Q, R, P, N, model), ...
                    U, [], [], [], [], ...
                    -umax*ones(N,1), umax*ones(N,1), [], opts);
        us(k) = U(1);                      % STEP 3: apply only the first
        x = model(x, U(1));                % the real plant moves
        U = [U(2:end); 0];                 % WARM START: shift the solution.
                                           % The handbook restarts from zeros
                                           % every step; shifting is cheaper
                                           % and is what real NMPC does.
    end
    xs(:,Ns+1) = x;
end

function VN = cost_function(U, x, Q, R, P, N, model)
% Section 4.6 verbatim. Note the dynamics are SUBSTITUTED IN by this loop,
% not imposed as constraints: only U is a decision variable. There is no
% F and G to use here, because the plant is nonlinear.
    VN = 0;
    for i = 1:N
        VN = VN + x'*Q*x + U(i)'*R*U(i);
        x  = model(x, U(i));
    end
    VN = VN + x'*P*x;
end

function report(tag, xs, us)
    xf = xs(:,end);
    fprintf('%s final = [%7.3f %7.3f]  |x| = %7.4f  max|u| = %.4f\n', ...
            tag, xf(1), xf(2), norm(xf), max(abs(us)));
end

function markers(x0)
    plot(x0(1), x0(2), 'ks', 'MarkerFaceColor','k', 'MarkerSize',6, ...
         'HandleVisibility','off');
    plot(0, 0, 'kp', 'MarkerSize',13, 'MarkerFaceColor',[.2 .9 .2], ...
         'HandleVisibility','off');
    xlim([-3.4 3.6]); ylim([-3.4 3.4]);
end

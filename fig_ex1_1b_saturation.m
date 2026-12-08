%% ========================================================================
%  Exercise 1.1(b)  --  Saturation makes the OUTPUT worse, not merely
%                       unprotected.
%
%  Produces: fig_ex1_1b_saturation.pdf  (vector, report-ready)
%
%  Same plant, same gain, same initial state. The ONLY difference between
%  the two runs is whether the input the plant receives is clipped to +/-1.
%
%  N. Omeoga, November 2026.
% =========================================================================
clear; close all

A = [1.1 2; 0 1];  B = [0; 0.1];  C = [-1 1];
x0   = [-1; 0.5];
ulim = 1;  ylim_ = 2.7;
rho  = 1;
nk   = 19;                               % k = 0 ... 19

Kinf = -dlqr(A, B, C'*C, rho);           % = [-1.0825  -7.2974]
fprintf('Kinf = [%.4f  %.4f]\n', Kinf(1), Kinf(2));
fprintf('closed-loop poles: %s  (|.| = %.4f)\n', ...
        mat2str(round(eig(A+B*Kinf),4)'), max(abs(eig(A+B*Kinf))));

% ---------- run twice: unsaturated, then saturated -----------------------
[yU, uU, ~ ] = simulate(A,B,C,Kinf,x0,nk,false,ulim);
[yS, uS, vS] = simulate(A,B,C,Kinf,x0,nk,true, ulim);
%  vS is what the controller ASKED for during the saturated run. Plotting it
%  next to what it actually got is the whole explanation of the result.

k = 0:nk;

% ---------- report -------------------------------------------------------
[myU,iU] = min(yU);  [myS,iS] = min(yS);
nclip    = sum(abs(vS) > ulim);
fprintf('\n                 max|u|    max|y|    trough      at k\n');
fprintf('unsaturated     %7.4f   %7.4f   %7.4f    %3d\n', ...
        max(abs(uU)), max(abs(yU)), myU, iU-1);
fprintf('saturated       %7.4f   %7.4f   %7.4f    %3d\n', ...
        max(abs(uS)), max(abs(yS)), myS, iS-1);
fprintf('\nsteps spent clipped: %d\n', nclip);
fprintf('output excursion is %.1fx worse when saturated\n', myS/myU);

% ---------- figure -------------------------------------------------------
fig = figure('Position',[100 100 950 380],'Color','w');
% MATLAB R2026a applies the desktop's dark theme to new figures, which
% bakes a black background and grey text into exported PDFs. Force the
% light theme so the figure is legible on a printed page. The try/catch
% keeps this working on releases that predate the theme function.
try, theme(fig,'light'); catch, end


% --- left: output ---
subplot(1,2,1); hold on; grid on
yline( ylim_,'k--','LineWidth',1);
yline(-ylim_,'k--','LineWidth',1);
plot(k, yU, 'o-', 'LineWidth',1.5, 'MarkerSize',4);
plot(k, yS, 's-', 'LineWidth',1.5, 'MarkerSize',4, 'Color',[0.80 0.08 0.24]);
plot(iU-1, myU, 'o', 'MarkerSize',11, 'LineWidth',1.5, 'Color',[0 0.447 0.741]);
plot(iS-1, myS, 's', 'MarkerSize',11, 'LineWidth',1.5, 'Color',[0.80 0.08 0.24]);
text(iU+0.8, myU-0.35, sprintf('%.4f at k=%d', myU, iU-1), 'FontSize',8, ...
     'Color',[0 0.447 0.741]);
text(iS+1.5, myS+0.45, sprintf('%.4f at k=%d', myS, iS-1), 'FontSize',8, ...
     'Color',[0.80 0.08 0.24]);
text(nk, -ylim_+0.12, '|y| \leq 2.7', 'FontSize',8, 'HorizontalAlignment','right');
xlabel('k'); ylabel('y(k)'); title('Output'); ylim([-3.2 2.0])
legend({'','','unsaturated','saturated'}, 'Location','northeast', 'FontSize',8)

% --- right: input ---
subplot(1,2,2); hold on; grid on
% shade the stretch where the demand exceeds what the actuator can give
xc = find(abs(vS) > ulim, 1, 'last') - 1;
patch([-0.5 xc+0.5 xc+0.5 -0.5], [-3.9 -3.9 2.6 2.6], [0.80 0.08 0.24], ...
      'FaceAlpha',0.07, 'EdgeColor','none');
text(xc/2, 2.25, sprintf('%d steps clipped', nclip), 'FontSize',8, ...
     'HorizontalAlignment','center', 'Color',[0.80 0.08 0.24]);
yline( ulim,'k--','LineWidth',1);
yline(-ulim,'k--','LineWidth',1);
plot(k, uU, 'o-',  'LineWidth',1.5, 'MarkerSize',4);
plot(k, vS, '^--', 'LineWidth',1.1, 'MarkerSize',4, 'Color',[0.5 0.5 0.5]);
plot(k, uS, 's-',  'LineWidth',1.5, 'MarkerSize',4, 'Color',[0.80 0.08 0.24]);
text(nk, -ulim+0.12, '|u| \leq 1', 'FontSize',8, 'HorizontalAlignment','right');
xlabel('k'); ylabel('u(k)'); title('Input'); ylim([-3.9 2.6])
% Extra headroom at the bottom so the legend sits below the traces
% rather than on top of them.
% Short labels. The fully spelled-out versions were unambiguous but made
% the legend box wide enough to cover the bottom of the axes.
legend({'','','','unsaturated: demand = delivered', ...
        'saturated: demanded (not delivered)', ...
        'saturated: actually received'}, ...
       'Location','southeast', 'FontSize',8)

sgtitle('Exercise 1.1(b): saturation quadruples the output excursion', 'FontSize',11)

if ~exist('figures','dir'), mkdir figures; end
exportgraphics(fig, fullfile('figures','fig_ex1_1b_saturation.pdf'), 'ContentType','vector');
exportgraphics(fig, fullfile('figures','fig_ex1_1b_saturation.png'), 'Resolution',300);


%% ===================== local function ===================================
function [ys, us, vs] = simulate(A,B,C,Kinf,x0,nk,sat,ulim)
% Returns the output, the DELIVERED input, and the DEMANDED input.
% Keeping the last two separate is the point: during saturation they differ,
% and the gap between them is what drives the state away.
    x  = x0;
    ys = zeros(1,nk+1);  us = zeros(1,nk+1);  vs = zeros(1,nk+1);
    for k = 1:nk+1
        v = Kinf*x;                               % demanded
        if sat, u = max(-ulim, min(ulim, v)); else, u = v; end   % delivered
        ys(k) = C*x;  us(k) = u;  vs(k) = v;
        x = A*x + B*u;
    end
end

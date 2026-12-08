# ELEPT02 — Model predictive control on a constrained CSTR

MATLAB code for the MEng individual project *When Is MPC Worth It? Comparing PID and Model
Predictive Control in Simulation*.

Nnaemeka Omeoga · University of Sheffield · Supervisor: Dr Paul Trodden · 2026/27

This repository holds the scripts behind every number and figure in the interim report. Each
script prints the values quoted in the report when it is run, so any result can be reproduced
and checked directly.

## Requirements

MATLAB R2026a or later, with the Optimization Toolbox (`fmincon`) and the Control System
Toolbox (`idare`/`dare`). No other dependencies; the Model Predictive Control Toolbox is
deliberately not used, so that the problem formulation and the solver remain explicit.

## The plant

The exothermic continuous stirred-tank reactor of Example 3.20 in Rawlings, Mayne and Diehl,
originally due to Hicks and Ray. Two states (reactant concentration and reactor temperature),
one input (coolant flowrate, limited to 0 ≤ u ≤ 2). The task is to drive the reactor from a
stable cold steady state at (0.9831, 0.3918) to an unstable one at (0.2632, 0.6519) and hold it
there.

## Scripts

| Script | What it produces |
|---|---|
| `cstr_integration.m` | Integration-accuracy study and the stiffness result |
| `cstr_mpc_compare.m` | Closed-loop comparison of four controllers, `fmincon` interior point |
| `cstr_mpc_compare_sqp.m` | The same comparison with `fmincon` switched to SQP |
| `myrde.m` | Riccati difference equation |
| `cost_mats.m`, `cost_mats_sparse.m` | Cost matrices, condensed and sparse formulations |
| `predict_mats.m`, `predict_mats_sparse.m` | Prediction matrices, condensed and sparse |
| `constraint_mats.m`, `constraint_mats_sparse.m` | Constraint matrices, condensed and sparse |
| `ce31_rde.m` | Convergence of the Riccati recursion from arbitrary starting matrices |
| `ce41_rhlqr.m` | Minimum useful horizon on an unstable plant |
| `ce42_nmpc.m` | Nonlinear MPC sensitivity study, fifteen configurations |
| `fig_ex1_1b_saturation.m` | Cost of ignoring an actuator limit |

## Controller design

Deviation coordinates about the target, x̃ = x − xe and ũ = u − ve, with stage cost
x̃ᵀQx̃ + ũᵀRũ, Q = I₂, R = 1, horizon N = 40 steps of Δ = 3, no terminal penalty, and a terminal
equality constraint x(N) = xe where one is used. The prediction model is fourth-order
Runge–Kutta with twenty substeps per sampling period, a step of 0.15.

## Main results

Running `cstr_mpc_compare.m` (about 5 minutes) reproduces:

| Controller | Solver | Final state | ‖error‖ | Mean solve |
|---|---|---|---|---|
| Nonlinear MPC, terminal constraint | interior point | (0.254, 0.649) | 0.010 | 6.0 s |
| Nonlinear MPC, terminal constraint | SQP | (0.264, 0.651) | 0.001 | 1.4 s |
| Nonlinear MPC, no terminal constraint | interior point | (0.983, 0.393) | 0.765 | 0.8 s |
| Nonlinear MPC, no terminal constraint | SQP | (0.269, 0.649) | 0.006 | 0.9 s |
| Linear MPC, terminal constraint | either | (0.983, 0.391) | 0.766 | 0.2 s |
| LQR, input saturated | — | (0.983, 0.391) | 0.766 | < 1 ms |

Set `QUICK = true` near the top of either comparison script for a short six-step smoke test
before committing to the full run.

## Notes

Runge–Kutta with five substeps at a sampling period of 3 gives a step of 0.6 and does not merely
lose accuracy: it predicts that the reactor never ignites. The substep count is not transferable
between sampling periods — the step size is what matters.

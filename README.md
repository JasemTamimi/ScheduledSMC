# Position-scheduled sliding-mode control of an elastic beam–ball system

MATLAB simulation code for *Offline Optimization of Position-Scheduled Sliding-Mode Control for an Underactuated Elastic Beam–Ball System under Input Constraints*.

The comparison covers eight maneuvers, six controllers and seven combined figures. The default study uses a stored constrained schedule. It applies the optimized SMC torque directly and checks the magnitude and increment bounds without clipping that command.

## Run

Download and extract the repository or clone it. Open its root as the MATLAB current folder. Keep the four MATLAB functions and ScheduledSMC_Data.mat together in a writable folder.

First check the optimized controller alone. This runs all eight cases without the NMPC solvers and prints tracking errors and peak input values.

~~~matlab
run_ScheduledSMC('verify')
~~~

For the complete comparison, use MATLAB (study platform R2019b), Control System Toolbox and a compatible [CasADi MATLAB distribution](https://web.casadi.org/get/) with IPOPT. Add CasADi to the MATLAB path before running the study.

~~~matlab
[StudyAll, Figures, Report] = run_ScheduledSMC();
disp(Report.OutputFolder)
~~~

The full run solves online NMPC problems and may take considerable time. The other four controllers use explicit feedback. Outputs go to timestamped directories under Results. The program saves StudyAll.mat before plotting. Optional pdfLaTeX support builds a figure book. To regenerate plots and metrics without repeating the simulations, use

~~~matlab
run_ScheduledSMC('replot', StudyAll)
~~~

The seven sheets show position, tracking error, velocity, applied torque, torque increment, support rotation and a moving-baseline energy proxy. Each sheet contains all eight cases. See [METRICS.md](METRICS.md) for definitions. The historical v2 mode uses different command handling and is excluded from the paper comparison.

## Scope and checks

Each case lasts 10 s with 250 updates at 40 ms. Limits are 4 N m in magnitude and 0.35 N m per sample in increment. The optimized SMC uses a numerical feasibility tolerance of 1e-5 N m. This check applies to the simulated trajectories. It gives no general feasibility or hardware timing guarantee.

The archived MATLAB comparison yielded a mean of the eight optimized SMC position RMSEs of about 24.93 mm. Solver results and timings can vary across platforms. The independent replay in Reference uses a separate numerical integration and is intended for comparison.

## Stored offline design

ScheduledSMC_Data.mat supplies the 113-position predictor lookup and 13-knot schedules. Reference contains the initial and deployed tables in CSV and the three fitted-profile corrections in offline_solution.json. The deployment uses shape-preserving interpolation and reconstructs surface entry 8 by input normalization. S1–S5 and S8 enter the objective. S7 also enters fitting and feasibility checks. S6 is a post-design disturbance case.

This release reproduces controller evaluation from stored parameters. The separate pilot-fitting and nonlinear optimization pipeline is outside this release. No offline refitting is triggered by the MATLAB driver.

Copyright © 2026 Jasem Tamimi, Palestine Polytechnic University.

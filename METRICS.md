# Reading the numerical results

Each scenario lasts 10 s. The sampling period is 0.04 s. A row in StudyAll.Results is a scenario and a column is a controller. The column order is frozen NMPC, updated-contact NMPC, scheduled LQI, fixed LQI, untuned scheduled SMC and optimized scheduled SMC. The original names NonFrozen and NonScheduledLQI remain in the mode fields. The V2 metrics retain Gridwise tuned SMC to match the original table.

## Tracking

The signed error is e = 1000(s − r) in mm. RMSE, mean absolute error and maximum absolute error use all 251 state samples, including the terminal sample. Final error is signed. IAE, ISE and ITAE use trapezoidal quadrature for |e|, e² and t|e|. Velocity RMSE uses ds/dt minus the commanded velocity in m/s.

For single moves, the settling time is the first sample after which the position remains within 2% of the travel distance from the target and the speed stays below or at 0.005 m/s. An unsettled case returns NaN. Overshoot accounts for the direction of travel. In S8 the legacy settling and overshoot fields refer to the final target. Use the full error history, RMSE and maximum absolute error to evaluate the three moves.

## Torque

A run contains 250 commands. The preceding torque for the first increment is the initial holding torque. At every later sample the preceding torque is the previously applied command. The requested increment and the applied increment use that same preceding torque. The external S6 pulse enters the plant only.

* The torque and increment limits are 4 N m and 0.35 N m per sample.
* Slack equals the bound minus absolute demand. Negative slack records the excess even when it lies inside the numerical tolerance. Excess is the positive part of demand minus the bound.
* A sample is active if its margin is at most 1e-6 N m. A request is counted as changed if its absolute difference from the applied command exceeds 1e-9 N m.
* Violation counts use the declared 1e-5 tolerance. The direct SMC also checks exact equality of the stored request and applied torque.
* Torque total variation is the sum of the absolute applied increments, including the first. Effort is the sample period times the sum of squared held torques. This is an effort measure in (N m)² s. Mechanical work would require angular velocity.

## Model and structural quantities

Position projections count sampled corrections at the physical integration boundary. Intersample extrema use the integration points returned by ode15s. They provide sampled numerical evidence. They do not certify continuous-time bounds. A model lookup excursion beyond [0.02,0.58] m is recorded separately from use of a constant endpoint profile outside the knot range [0.06,0.54] m.

The kinetic and strain proxy uses the actual plant matrices and the bounded moving configuration at measured s. Its tail mean includes all samples from 9.00 s through 10.00 s. Inspect the rotation and proxy histories in addition to the position errors. The proxy is not a conserved mechanical energy. The display floor in Figure 7 never enters the metrics.

## Timing and solution status

Online time starts with reference evaluation and ends after the applied torque and any controller integral update are available. It excludes model setup, the plant solve and plotting. Solver time covers NMPC attempts and the additional correction pass. It excludes production of the earlier frozen-controller seed for updated-contact NMPC. The 95th percentile uses linear interpolation at 1 + 0.95(n − 1) in sorted order. Standard deviations are sample standard deviations. Deadline misses count recorded times strictly greater than 40 ms.

A restart, a failed controller update, a retained previous torque and a completed second pass are distinct events. Iteration counts include only values returned by successful solver calls with iteration data. Missing quantities are NaN. No online solver is used by LQI or SMC. Compare complete online times across all controllers.

## Sliding-mode diagnostics and comparisons

The frozen residual compares the next physical state in the current surface coordinates with the prescribed reaching value. The scheduled residual uses the next measured position and updated surface. Its last value is evaluated outside the online timer. Older records without this diagnostic display NaN. The k/phi extrema are descriptive. The normalization error measures the largest departure of lambda transpose times B_d from unity.

The sampled design score applies the same trajectory functional retrospectively to the six controllers. It excludes regularization on the shared design parameters. Each controller uses its own synthesis objective. The offline design objective also includes correction regularization and averages its trajectory terms over S1–S5 and S8.

Summary rows average the eight scenario RMSE values with equal weights. They do not pool all samples before taking a root. The comparison table reports 100(1 − RMSE_optimized/RMSE_benchmark), so positive values indicate lower optimized SMC error. Its time ratio is mean benchmark time divided by mean optimized SMC time. Values greater than one favor the optimized SMC on computation. Peak torque and total variation differences are optimized minus benchmark. An undefined ratio is NaN.

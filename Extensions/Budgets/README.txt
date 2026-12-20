Query allocation and fifth-power certificates

Run budget_replay in MATLAB R2024b from this directory, then run
  python analyze.py
Both commands write the tables into this directory by default. An alternative
is to supply the same output directory to both, for example
  budget_replay('curves')
  python analyze.py curves

Use MATLAB with Signal Processing Toolbox and Python 3.10 or later with
NumPy and pandas. At the repository root, Code_and_Data contains
model_data/decision for the configuration and training and loading inputs,
models/decision for the equilibrium, prediction and counting routines, and
reference_data/decision/histories for the 384 reference demands per path.
Data/S5_All_Checkpoints.csv contains the original stopping prefixes.

The six operators each contribute twelve histories. Each policy orders the
32 distinct load states of a closed 33-endpoint history. Every ordered
sequence continues through all budgets. Counts exclude calibration. The
first and closing endpoints share the same correction. Policies and budgets
within a history are paired. The goal policy uses hybrid intervals for
ranking. The global comparison changes only the stopping test and holds
the entire order fixed.

Tables

All_budgets.csv lists one fifth-power state per path, policy and query
budget. The chosen index is the last queried endpoint or zero at budget
zero. The point index maximizes predicted demand. The columns width and
loss give the hybrid interval width and the certified loss bound. Their
global counterparts are rootwidth and rootloss. The lower column is the
selected lower bound. The competitor column is the largest upper bound at
any other site. The competing column is zero when that upper bound is zero
and otherwise equals the positive part of one minus lower divided by
competitor. The predicted column is the maximum predicted demand.

Location_components.csv gives the largest lower and upper bounds, the
common width term and the additional location term. The latter uses the
difference between the largest and selected lower bounds divided by the
largest upper bound. Both terms are zero for zero maximum upper bound.
Components are formed in memory before decimal export.

Budget_details.csv records the first qualifying budget under simultaneous
or separate width and loss limits w and r. Each delay indicator compares
the joint budget with the first passing budget for the other criterion.
The actual column uses complete reference histories at the first jointly
qualifying budget. The global_pass column tests the global pair at that
same state. Budget_summary.csv aggregates these results over 72 histories
per policy. All widths, losses and limits are fractions.

Fixed_budgets.csv counts simultaneous passes at each exact budget for the
primary limits of 0.10 and 0.05. These are not cumulative counts. The
By_operator.csv table sums goal-policy first-passage budgets and reports
the reduction relative to the global test in percent.

Terminal_selection.csv evaluates the competing bound at the primary
hybrid stopping states. A reduction greater than 1e-12 counts as a strict
improvement. Certified zero loss requires the selected lower bound to
reach or exceed the largest competing upper bound. Width_tradeoff.csv
compares first passage for the primary rule, either individual criterion,
and the width implied by a loss limit of 0.05. The extra column measures
the difference between joint and width-only stopping budgets.

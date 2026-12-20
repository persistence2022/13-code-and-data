RAINFLOW EQUIVALENCE AND PAIRED POLICY TIMING

Place Analysis_Code beside Code_and_Data and add Analysis_Code to the MATLAB path.
MATLAB R2024b and Signal Processing Toolbox provide the tested numerical interface.
The functions also accept an explicit Code_and_Data directory.

  addpath('path/to/Analysis_Code')
  equivalence = verify_rainflow_equivalence;

The equivalence function compares all five public rainflow columns and cycle
order for 147591 finite-alphabet histories and five floating-point examples.
An optional second argument selects a directory for the returned JSON report:

  equivalence = verify_rainflow_equivalence(codeRoot, outputRoot);

The complete benchmark uses three paired sweeps, six operators, twelve paths
per operator and three policies. Both implementations use two computation
threads and the same fitted maps. The public implementation is a fresh copy
with only the count_current_demand call changed from rainflow_short to rainflow.
All other model files are identical. Input code and reference data are read only.

  timing = benchmark_rainflow(codeRoot, outputRoot);

The output directory must lie within the workspace containing Analysis_Code
and outside Code_and_Data. If omitted, Benchmark_Output is created beside
Analysis_Code. A fresh subdirectory holds the local model copies and results.
No temporary files are placed in the system temporary directory.

Each operator's 27 calibration solutions and map fitting precede timing. An
untimed goal-policy warmup precedes each sweep. Pair order is public/short,
short/public, public/short. Online totals sum the complete policy timers.
calibration, fitting, warmups, scientific comparisons and file operations are
excluded. Model output equality is checked after every pair with timing fields
removed. Query decisions, fields, intervals and stopping outcomes must match.

A smaller functional check uses one operator, one path, three policies and one
pair. The returned mode is smoke and full_cohort is false. These times describe
only that small check and are not estimates for the complete 72-path cohort.

  smoke = benchmark_rainflow(codeRoot, outputRoot, 'Smoke', true);

The functions restore the previous MATLAB path and computation-thread setting
when finished. Source files, input definitions and scientific reference data
are never replaced. Local copied model files and CSV/JSON results remain in
the selected output workspace for inspection.

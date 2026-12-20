Matched cost on the centre-aligned strip

Use MATLAB R2024b with Signal Processing Toolbox. The scale study uses
the contact protocol, map fitting, demand counters and enclosures in
Code_and_Data/models/engineering/models/contact. Keep the folders in
their supplied relative positions. From Extensions/Scale in MATLAB,
choose a fresh output location that is separate from the supplied data.

    out = fullfile(tempdir,'strip_measurements');
    run_scale(fullfile(out,'pilot'),'pilot');
    run_scale(fullfile(out,'results'),'study',1);
    run_scale(fullfile(out,'path_B'),'study',2);
    run_scale(fullfile(out,'path_C'),'study',3);
    scale_summary(out);

To summarize the supplied tables, run scale_summary from this folder.
The summary uses the independent 95-site demands supplied in
Extensions/Mesh/Fixed_Point_Demands.csv. Repeat the mesh study there
if an independent recomputation is desired.

Study conditions

Path A uses the phase-coupled load. The supplementary paths B and C
use the harmonic mixture and biased cycle. The labels results, path_B
and path_C correspond to A, B and C. These deterministic histories on
one operator are paired by loading path across methods. Each comprises
64 different load vectors and one repeated closing endpoint. Each of
the 93 prescribed plate coordinates lies at a cell centre of the
192 by 24 mesh. The remaining two observations are bolt stresses.
The pilot uses 17 endpoints and 64 by 8 elements.

The physical operator and force tolerance are those of the plane-stress
contact study. The Armijo line search evaluates the change in potential
using the residual and quadratic elastic increment. For a foundation
displacement v and increment d the nonlinear remainder is proportional
to min(v+d,0)^2 - min(v,0)^2 - 2 min(v,0)d. A spring compressed at
both endpoints contributes d^2 within that expression. This form avoids
subtracting two large total energies near equilibrium. All four
policies use the same equilibrium solver with a maximum nodal residual
of 1e-7 N for queried and calibration solves. Retained predictions are
bounded by their full residual at the stopping state.

The direct method solves every distinct equilibrium and certifies the
terminal history once. Uniform, residual-priority and cycle-weighted
(goal) allocation use one learned-contact predictor fitted to the
same 27 calibration inputs per path. Each query replaces the selected
state and its closing duplicate if present. Every checkpoint includes
all 95 sites. The width and loss limits are 0.10 and 0.05 for the
fifth power. Counts for the third power use those terminal histories.
All paths use the prescribed calibration grid, independent of the
test-load order. The three calibration fits share one operator and
identical inputs, so one fit suffices when evaluating the paths together.

Timing and quantities

Setup.csv contains the mesh, common assembly and dual setup time, the
27-state training time, the fit time including ridge selection, and
the affine patch error. N counts endpoints. Loads.csv contains forces
in N. The 17-endpoint path A warms all four methods before measurement.
The two-thread setting and three repeats are common to all paths.
The cyclic order starts with direct, uniform, residual and goal, then
shifts one position to the left per repeat.

Timing.csv reports wall seconds in fields ending in _s. Online time
includes prediction, nonlinear queries and all required demand and
certificate evaluations. It excludes common assembly and dual setup,
warm-up, calibration, disk input and output, and comparisons to the
full reference. The separately timed components exclude control flow
and some data movement. The column online_with_training_s charges
training and fitting once for each standalone adaptive assessment.
The direct method uses no calibration. factorizations_predictor counts
distinct learned masks. The numbers of repeats describe time variation
on one workstation. Times depend on system load and hardware.

Trajectory.csv records the cumulative distinct query count, selected
load index (zero before querying), width and loss bound for each
allocation. Demand.csv gives the terminal fifth-power values and their
bounds for all 95 sites, with the direct demands. Both tables use
the first repeat. The code compares the query order across repeats.
Site numbers and load indices are one-based.

Summary.csv aggregates the three timed repeats by path and policy.
The independent discrepancy is the largest absolute fifth-power
demand difference across sites divided by the independent peak for
that path. Combined.csv adds online times for matching repeat numbers
over the three paths before taking the mean, minimum and maximum.
Its final field estimates the cost of a shared calibration by adding
the average measured training and fitting time once to the mean total
online time of each adaptive policy. Query totals exclude calibration.



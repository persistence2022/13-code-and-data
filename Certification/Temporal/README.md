# Temporal bounds on the ring histories

This experiment applies the fifth-power finite-block certificate to the 72 principal ring histories and 216 additional histories. The additional grid shares the six operators and the calibration data with the principal set.

## Running the calculations

From the data root, run

    python -B Certification/Temporal/replay_temporal.py
    python -B Certification/Temporal/adaptive_temporal.py --repeats 4

Both scripts write to `Certification/Temporal/recomputed`. Use `--out` to choose another directory. Use a fresh Python interpreter with assertions enabled. The calculations require Python and NumPy. The measured environment appears in `runtime.csv`. The scripts request one BLAS thread before importing NumPy.

The companion modules in `Certification/Ring` supply the equilibrium solver, prediction, cycle counting, query rule and reference data access. The inputs in `Code_and_Data/model_data/decision` define the structural operators, calibration data, prescribed principal loads, reference stress and numerical guard. The additional loads follow `site_choice.fixed_grid`. Each path has 32 query positions and a repeated terminal load. The repeated endpoint receives the correction at the initial load. All 384 sites are tested at each budget. The selected site maximizes demand at the unshifted prediction, with first-index tie breaking. Acceptance requires relative peak width at most 0.10 and a strongest-rival loss bound at most 0.05.

## Fixed-order comparisons

The replay uses the query sequence in `Certification/Ring/selection_paths.csv` for the interpolated predictor. Each prefix gives a periodically interpolated correction. The terminal prefix extends to the inclusive stop, so all the earlier rival stops are available. For the frozen predictor, the predicted contact set determines a linear solve at each of the 32 distinct positions. The predicted states with Euclidean residual norm above 1e-7 N are then ordered by decreasing initial structural dual norm. Each query replaces one state and leaves all other distinct positions unchanged. Both predictors use the same calibration data. The frozen procedure involves 9,216 linear predictions in addition to its nonlinear queries.

The replay computes the direct solutions in advance. A prefix uses these displacements only at locations already queried. Direct demands enter the subsequent error comparisons. The script evaluates all budgets in a batch and makes no timing comparison from these operations.

The baseline intersects local, weighted-root and ordered bounds from the original and translated centres. The secant variant also intersects the corresponding bounds at the secant centre. The following suffixes identify further intersections at the stated centre.

- `lower` adds the demand of the backward-forward interval projection as a lower bound.
- `paired` adds the projected lower bound and the paired-radius upper bound.
- `temporal` adds the projected lower bound and the time-ordered variation envelope. At each budget, dynamic programming is needed only where an existing upper endpoint exceeds the smaller of the largest lower endpoint and the selected lower endpoint divided by 0.95. Smaller upper endpoints cannot govern either decision. The discrete envelope takes the largest slope to a later vertex at each step. All sums use full cycles twice and half cycles once before multiplication by one half.

`fixed_paths.csv` reports the predictor, path, contact-set count, number of budgets including zero, and the one-based query order. The column named for each method gives the number of queries at joint acceptance. Its suffixes `_width`, `_width_loss`, `_site`, `_loss`, `_W` and `_risk` give the first width-only budget, its actual loss, the jointly accepted site, its actual loss, the accepted relative width and the accepted loss bound. Sites are one-based. The two `_envelopes` columns count the site and budget combinations requiring the dynamic program. `fixed_totals.csv` aggregates the outcomes. Earlier and equal stopping counts refer to the baseline for the same predictor.

Numerical comparisons against recomputed demand allow 1e-14 times one plus the reference demand. The separate stress checks allow 1e-11 MPa beyond each guarded radius, and the check for containment of the secant interval in the translated one allows 1e-10 MPa. The tests use floating-point arithmetic. These comparison allowances do not relax either stopping criterion.

## Online comparisons

The four procedures use the 72 principal paths. The direct and cached procedures and the ordered rival baseline use `matched_cost.py`. The ordered baseline exploits containment by sorting only at the translated centre. The secant and temporal procedure adds the secant intervals and refines them as above. At each step both adaptive procedures recompute the cycle weights from their current site bounds, choose the next query, solve the equilibrium at that load, and interpolate the corrections. The archived adaptive order is used for comparison only after each timed batch. Every terminal interval is checked against `Code_and_Data/reference_data/decision/histories`.

One full warm-up precedes the reported sweeps. The second sweep reverses the first. The third rotates the first order by one method and the fourth reverses the third. Each adaptive strategy incurs the full calibration and fitting costs of six fits, each reused across twelve paths. Common setup evaluates the structural dual norms. The online interval includes prediction, querying, counting, ranking and all stopping tests, plus the formation and application of the secant operators where used. The total adds common setup and any calibration and fitting. Inputs, writing, reference calculations and retrospective comparisons are outside the measured intervals. Wall times vary with hardware and system load.

- `online_paths.csv` contains the terminal decisions and acquisition sequences. The first timed sweep supplies these rows. Direct and cached procedures have no adaptive queries. The sweep table gives their total call counts.
- `online_sweeps.csv` gives work and elapsed seconds for each method in each repetition. Calls count solved states for direct and adaptive procedures and misses for the contact-set cache. Contact factors count factorizations for these solves or new maps. They exclude the separate structural and secant operations for certification. Checks count path-level evaluations. Envelopes count processed site histories across all budgets. The common timing schema retains the compression trial field, zero for all four strategies here.
- `online_totals.csv` gives counts and the minimum, median and maximum elapsed seconds. For a paired contrast, subtract timings within each repetition before summarizing differences.

All widths, loss bounds and observed losses are fractions. Query counts exclude the 162 calibration equilibria and any direct solves used only to define reference demands. Timing records for this experiment constitute a separate set of sweeps from the broader strategy comparison in `Certification/Ring`.

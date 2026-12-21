# Midpoint correction and temporal certification on the ring

The two experiments compare the original two-centre certificate with a single linear correction at each check. The nominal site maximizes fifth-power demand at the original prediction. All adaptive and fixed-order stops require a relative peak width of at most 0.10 and a strongest-rival loss bound of at most 0.05. The paths, units, guard, predictors and interval constructions are described in the companion README.

## Reproduction

From the data root, run the following commands with Python and NumPy in a fresh interpreter with assertions enabled.

    python -B Certification/Temporal/fixed_update.py
    python -B Certification/Temporal/ring_controls.py --online --repeats 4

The default output directory is `Certification/Temporal/recomputed`. Use `--out` to choose another directory. The inputs include the companion modules, `fixed_paths.csv` and `online_paths.csv`. To regenerate the latter two inputs, run the companion scripts as described in the README and supply the regenerated files in this directory. The online experiment requests a single BLAS thread before importing NumPy. The recorded platform, software and BLAS settings are in `control_runtime.csv`.

## Correction and selection

Let H = K⁻¹ and A = (K + diag(k))⁻¹, where K is the structural stiffness and k contains the diagonal contact stiffnesses. At each check, compute the force residual r at every sample of the current prediction u. For each sample with Euclidean residual norm above 1e-7 N, form y = u − (H + A)r/2. All other samples retain y = u. The stress at a corrected sample is the centre of the secant interval. The two methods differ in the radius and subsequent demand bounds.

For the midpoint control, evaluate the residual at y and construct the same local, weighted-root and ordered bounds as for u, using the two centres associated with y. Intersect these bounds with the original two-centre bounds. The nominal choice remains the one at u. Discard y before the next prefix. In the online calculation only changed samples require another residual evaluation and structural solve. If no sample exceeds the threshold, the original two-centre bounds suffice. Both online two-centre evaluations exploit containment by sorting only at the translated centre.

## Fixed query orders

`fixed_update.py` replays the stored prefixes for the 72 principal and 216 additional histories with both the periodic interpolation and the frozen predictor. It recalculates the original certificate, checks its stopping counts against the archive, and recomputes the intersection with the midpoint control. It pairs these counts by path and predictor with the archived secant plus projected lower bound and secant plus temporal bounds from `fixed_paths.csv`. The archived orders and the site at each prefix are common to all four columns. The procedure computes all prefixes in batches. It checks every site against the direct demands with a comparison allowance of 1e-14 times one plus the reference demand and checks the loss bound with an allowance of 1e-11. Neither allowance enters the stopping tests.

- `update_paths.csv` gives nonlinear queries at joint acceptance for each method. It also records the one-based site, relative width, loss bound and realized loss for the midpoint control.
- `update_totals.csv` aggregates these counts. The before, tied and after columns compare query counts on each path. The two update columns count corrected samples through the midpoint stop, including the initial check. The suffix 32 excludes the repeated terminal sample and 33 includes it. Each sample is counted again if it needs correction at a later check. These counts describe the prefixes up to acceptance. The batched replay evaluates full arrays, including later prefixes and unchanged rows, and supplies no timing comparison.

## Online decisions and timing

`ring_controls.py` evaluates all five procedures on the 72 principal histories. The direct procedure solves all 32 distinct states per path. The cache tests affine contact maps, building maps on misses and resetting the cache for each operator. Each of these procedures evaluates the single-centre certificate once per path, using the peak upper endpoint in the loss test.

The three adaptive procedures start with the same fitted predictor. At each unsuccessful check they independently recompute the cycle weights and rerank the remaining samples using their own current site intervals. All three use the uncorrected nominal stress history and its structural residual norm in the score. A query solves the contact problem at the chosen load. Periodic interpolation then propagates the differences between the queried equilibria and the fitted predictor. The ordered procedure uses the original two centres. The midpoint procedure intersects the original and corrected two-centre bounds. The secant and temporal procedure intersects the original and secant bounds, projects all interval histories, and evaluates the temporal envelope on the sites selected by the cutoff in the README. Archived orders enter only after each timed batch.

One complete warm-up precedes four timed sweeps. The second sweep reverses the first. The third rotates the first by one method and the fourth reverses the third. Every sweep prepares the six operators once. Each total includes the same common setup for the structural dual norms. Each adaptive total also includes all 162 calibration solves and all six fits, one per operator for twelve paths. The online time includes any predictor evaluation, cache construction, nonlinear queries, interpolation, residual evaluation, interval formation, rainflow counting, ranking and stopping. It also includes formation and application of any explicit inverse operators used in the midpoint and temporal methods. Input loading, reference comparisons, summaries and output are outside the timed intervals. Compare times within a sweep before summarizing paired differences.

- `control_paths.csv` gives the first timed sweep's decisions, one-based sites, adaptive orders and query counts. Direct and cached procedures have no adaptive queries. The script checks every terminal site interval against the direct reference and compares acquisition orders across repetitions.
- `control_sweeps.csv` reports work, position and times in seconds for each method and repetition. `control_totals.csv` reports the invariant counts and maxima together with the minimum, median and maximum times.
- `calls` counts direct or adaptive solved states, or cache misses. `contact_factors` counts contact factorizations or newly built maps. Calibration costs are separate. `map_tests` counts attempts to reuse an existing map. Compression trials are zero in this experiment.
- `checks` includes the initial test on each path. `update_checks` counts checks with any correction. The update columns use the same 32 and 33 conventions as in the replay. `certificate_residuals` and `structural_rhs` count sample residual evaluations and right-hand sides for structural solves in certification, including corrected rows. These counts exclude residual evaluations within the equilibrium solver and setup for the site norms.
- `explicit_inverses` counts the two dense inverses per operator for the midpoint and temporal methods. `midpoint_actions` counts products with their preassembled half-sum. The temporal method uses one sum and one difference action per sample, plus one difference action per site and operator for the secant radius. These are matrix-vector counts, including batched products, with no conversion to an equivalent number of nonlinear solves.
- `rain_histories` counts site histories passed to the centre-based rainflow routine. `ordered_histories` counts the subset sorted for ordered bounds. `projected_histories` counts the separate evaluations of projected demand. `envelopes` counts site histories processed by the temporal dynamic program across all checks.

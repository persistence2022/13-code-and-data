# Long finite records for the two-beam contact problem

## Reproduction

Run the following command from this directory with Python, NumPy and assertions enabled.

    python -B long_records.py --repeats 4

Keep `two_beams.py` and `beam_stops.csv` in the same directory. The model module provides the geometry, load paths, residual, cold reference solver and finite-block counter. The script reads the earlier stopping table to compare the translated baseline against the recorded strongest-rival stops. All decisions are computed from the current predictions and equilibria. Results go to `recomputed` by default. Use `--out` to select another directory. Use `--repeats 0` to generate only the record-level results and counts. The program requests one BLAS thread before loading NumPy.

The eight phase angles range from 0 to 315 degrees in steps of 45 degrees. Each phase is sampled at 257 and 1025 points including both ends. The loads contain a drift. The two endpoints are distinct, and the cycle counter retains open ranges with half weight. The sample interval and the spacing in time of the anchors both decrease by a factor of four on the finer grid. The two sets of eight histories are paired by phase.

## Common decision and comparators

Each method selects the first site attaining the largest nominal fifth-power demand at the translated centre. The width is twice the span of the peak interval divided by the sum of its endpoints. The loss bound is the positive part of one minus the selected lower bound divided by the largest rival upper bound. A zero denominator gives zero in either test. The limits are 0.10 and 0.05, respectively. The reported stop is the first tested budget satisfying both limits. The inclusive loss bound used for the main stops in `beam_stops.csv` also includes the selected site in the denominator. The comparable column in that file is `rival_corrections`.

- `warm` solves each state in sequence using the last equilibrium mask, starting fully compressed. It performs one terminal check with the translated weighted and local bounds.
- `shifted` uses the same bounds on predictions and corrected histories.
- `ordered` intersects weighted-root, ordered-range and stable local bounds at the raw and translated centres. The ordered ranges include repeated full-cycle entries and zero padding through the original sample count minus one.
- `projection` adds the projected minimum of the translated box.
- `secant_projection` intersects the two-centre bounds with all three corresponding bounds at the secant centre and adds the projected minimum of the secant box.
- `temporal` uses the same secant lower endpoints and refines upper endpoints with the time-ordered variation envelope where required by the decision.

All methods after `warm` solve every sixteenth state, including both endpoints, from a fully compressed initial mask. Linear interpolation of the equilibrium anchor states supplies the predicted contact signs for one frozen linear solve at every other sample. The residual test uses a tolerance of 1e-7 N. Unbalanced predictions are corrected in descending order of the original structural dual norm with stable tie breaking. The budget grid contains zero, multiples of eight and every integer over the last eight corrections. Only changed states require new residual actions. All stress intervals include a 1e-8 MPa guard.

## Conditional upper refinement

Let L be the largest lower endpoint and let l be the selected lower endpoint. The width test allows an upper endpoint up to (2.10/1.90)L. Each rival must also satisfy the cap l/0.95. With lower endpoints fixed, both tests are monotone in every upper endpoint.

The procedure accepts immediately if the current upper endpoints suffice. Otherwise let d be the demand at the secant centre of a site and H its current upper endpoint. The centre is a member of the secant box, so its demand cannot exceed the temporal upper bound of that box. The smaller of H and d is therefore a lower bound on the upper endpoint after refinement. If the decision fails even with these lower estimates at all sites, the current budget can be rejected. These estimates are used only for this rejection test.

The remaining sites are visited in decreasing order of excess over their respective caps. The procedure stops when the tests pass or a refined endpoint still exceeds its cap beyond a relative comparison margin of 1e-13. It retains unused upper bounds. The margin affects screening only. The final comparison uses the original thresholds. The recorded intervals may therefore be wider than a simultaneous refinement of all sites at the same budget.

An interior interval is omitted from the dynamic program if every admissible sample lies strictly between its immediate neighbours in the same direction. For a fixed history, consider the maximum variation of any subsequence with at most q increments. If the subsequence uses that sample, its variation is convex as a function of the sample with all other entries held fixed. At least one adjacent value gives variation as large. Replacing the sample by that neighbour preserves order, and repeated indices can be merged. Conversely every subsequence of the shorter history is available in the original record. This proves equality for every q, extending the shorter sequence of maxima by its terminal value. The upper concave envelope then gains only zero slopes. In the untimed calculations the program also evaluates every requested envelope on the full record.

## Work, accuracy and timing

`long_paths.csv` gives one row per grid, phase and method. Sites are one-based and follow the ordering in `README.md`. `long_counts.csv` sums work over eight phases per grid and method and reports the corresponding maximum errors, widths and risks.

- `queries` counts solved nonlinear states including anchors and corrections. For direct solution it is the sample count. `rhs` counts mechanical inverse applications, including all frozen predictions and all active-set iterations.
- `mechanical_matrices` counts distinct masks used by mechanical solves. `matrices` counts all dense inverses built with one shared mask cache per method and record. It includes the structural inverse and reuses the fully compressed inverse for the secant bound and contact solves.
- `structural_actions` and `secant_actions` count applications of the structural and fully compressed inverses to residuals. `observation_actions` counts observation rows applied to the structural inverse and, where needed, to the inverse difference.
- `checks` counts tested budgets. `excluded` counts budgets rejected by the centre-demand test. `rejected` counts early exits on a violation after upper refinement. `envelopes` counts actual site-level dynamic programs in the decision procedure. `dp_samples` sums the retained record lengths over these calls.
- `lower` and `upper` are the peak endpoints at acceptance. `truth` is the peak from the cold direct solver and `nominal` is the translated peak. `nominal_error` is their absolute difference divided by the direct peak. `risk` bounds the observed relative loss `loss` of the selected site. All ratios are fractions.
- Over all tested budgets, `stress_excess_MPa` is the largest positive stress enclosure violation across centres, sites and samples. `demand_excess` is the largest positive site-demand violation divided by the direct peak. `envelope_difference` is the largest absolute difference between reduced and full dynamic programs divided by one plus the full envelope value. The checks allow 1e-8 MPa for stress and 1e-10 for the two normalized comparisons. These tolerances do not change acceptance.

The untimed calculations exercise all records and methods once before the sweeps. `long_sweeps.csv` gives elapsed seconds per eight-record batch, with method order reversed on the second sweep and rotated by one place before the third sweep and its reverse. `long_timing.csv` gives minimum, median and maximum batch times and the median time spent updating stress bounds and evaluating the decisions. `long_runtime.csv` records the computational environment.

The timed interval includes fresh inverse caches, fixed observation norms, prediction, query ordering, equilibrium iterations, residual actions, cycle counting, interval evaluation and stopping. The bounds subtotal includes residual and stress updates and interval evaluation. Module import, assembly of the common model, load generation, direct reference calculations, numerical comparisons, full-record envelope comparisons and file output are outside the timed interval. Wall times depend on hardware and system load.

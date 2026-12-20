Matched timing of the ring strategies
=====================================

From the data root, run

    python Certification/Ring/matched_cost.py --repeats 4

The script writes six CSV files to Certification/Ring/timing_results. Use --out to change the destination and --root to specify the data root. The distributed CSV files beside the script contain the reported measurements. Only Python and NumPy are required. The timing runs used an Intel Core i9-14900KF processor. See cost_environment.csv for the operating system, Python, NumPy, BLAS and thread settings. Start a fresh interpreter so the thread limits take effect before NumPy loads. The Windows build used here also reports the BLAS thread count directly. Other builds may report 'not probed'.

Problem and inputs
------------------

Under Code_and_Data/model_data/decision, study_inputs.json supplies six operators, 27 calibration loads and 12 evaluation paths per operator. The script reads the reference stress and numerical guard from algorithm.json. The ridge penalties in operator order are 0.01, 1, 0.01, 0.01, 0.01 and 1. Each path has 32 distinct query positions and repeats its first load at position 33. The repeated endpoint receives the same correction. Stress histories cover 384 sites. Adjacent stresses differ for the supplied histories. All strategies use fifth-power rainflow demand and require a relative peak width of at most 0.10 and a loss bound of at most 0.05.

After each timed sweep, the script compares the 384 terminal intervals per path with the fifth-power demands in Code_and_Data/reference_data/decision/histories. It also compares the order, first stopping budget and selected site for the adaptive methods with online.csv and ordered_online.csv in Certification/Ring. Reference results do not enter a prediction, a query or a stopping decision. Changes to the numerical libraries can alter closely spaced rankings.

Strategies
----------

direct solves the 32 states of each path in a batch. Each state starts from zero displacement. The active-set iteration solves one linear system per unresolved state per step. Its residual tolerance is 1e-7 N and its iteration limit is 11.

compressed constructs the all-closed linear map once per operator. The preload balances the contact force at zero displacement. Each trial that violates the all-closed inequalities goes to the same solver as direct.

cached tests stored affine maps in insertion order. A cache miss triggers a search for a consistent contact set with a limit of 40 iterations. The search builds each missing map once. Maps persist across the 12 paths of an operator within a sweep.

All three strategies evaluate a terminal certificate at the original stress centre. The remaining five use the same fitted predictor, cycle-based query rule and periodic interpolation of equilibrium corrections.

local intersects the uniform root bound with the local bound wherever the cycle comparisons are stable. It uses the original stress centre and the inclusive decision rule.

combined_inclusive and combined_rival intersect the weighted root and applicable local bounds at the original and translated centres. The inclusive loss denominator uses all sites. The rival denominator omits the selected site.

ordered_inclusive and ordered_rival additionally intersect with the ordered-range interval at the translated centre. Each full range appears twice and each half range once. The sorted vector is padded to length 32, with the uncertainty allowance retained at padded zeros. The translated ordered interval is contained in the original ordered interval, so only one sort per site and check is needed. These two strategies correspond to add_both in ordered_online.csv. The four combined and ordered strategies share the same implementation. Only the ordered strategies allocate and sort the range vectors. The original nominal demand selects the site for every strategy.

Timing and interpretation
-------------------------

One untimed warm-up precedes four timed repetitions over the same 72 paths. Each repetition uses the same setup measurements for all applicable strategies. The first repetition follows the strategy order above. The third starts three positions later, with wraparound. The second and fourth reverse the preceding order. All timings are elapsed seconds from perf_counter. Machine load and hardware affect the times.

The common setup computes the dual norms for all six operators. Calibration solves 162 states and fitting constructs six predictors at the prescribed penalties. Each fitted predictor is reused for all 12 paths of its operator. The online time includes prediction where applicable, equilibrium queries or map processing, residuals, stresses, rainflow calculations, interval evaluation, site selection and stopping. For the adaptive strategies it also includes query choice and interpolation. Compression and cache construction occur inside the online measurement. Total time adds the common setup to each strategy and the full calibration and fitting costs to each adaptive strategy. Reading files, selecting penalties, generating the reference data, comparing results against the references and writing files are outside the timed workload.

Output fields
-------------

cost_setup.csv gives the three setup times, calibration state and factorization counts and number of fits per repetition.

cost_paths.csv gives one row per strategy and path from the first timed repetition. Site and query indices are one-based. The fields width, loss_bound and observed_loss are fractions. The excluded_sites field counts reference demands outside their terminal intervals. The adaptive_order field lists the queries in acquisition order.

cost_sweeps.csv gives costs and work counts for each strategy and repetition. The calls field counts online state solves for direct, compressed and adaptive methods, and cache misses for cached. These work units have different costs. The contact_factors field counts linear systems factored in the online state solves and initial map construction, including newly built cache maps. It excludes common setup, calibration, predictor fitting and residual evaluation. The largest_iterations field gives the highest iteration count in a state solve or cache search. The compression_trials field counts all-closed trials. The map_tests field counts lookups of existing maps before a cache miss or hit. The checks field counts path-level interval evaluations. The stress_histories field counts site and centre combinations over these evaluations. The ordered_histories field counts the subset with sorted ranges. The max_observed_loss field is the maximum over paths.

cost_summary.csv gives the work counts and the minimum, median and maximum times across repetitions. cost_paired.csv pairs strategies within each repetition. The calls_saved field is baseline minus comparison. The online_delta_s field is comparison minus baseline. The online_ratio and total_ratio fields divide comparison time by baseline time. The paired differences include the effects of any changes in the query sequence and stopping budget. Use these files together for this benchmark. The separate benchmark.py script uses a different fitting schedule and set of methods.
# First acceptance on the ring

Run a fresh Python 3.12 process with NumPy 2.3.5 from the repository root.

    python Certification/Ring/site_choice.py

The default destination is Certification/Ring/recomputed. Use --out DIRECTORY for another destination. The calculation imports ordered.py and reads the prescribed operators, training loads and principal paths from Code_and_Data/model_data/decision. See README_ordered.txt for the numerical conventions. The ridge penalties and cycle weighting factor remain fixed. For each ring, the training box contains all the evaluation loads. The 36 additional paths have 32 distinct loads and a repeated closing sample. Their three components in N are given in phase_loads.csv. The phase is in degrees and the amplitude is in kN.

The program evaluates a common adaptive query sequence up to the inclusive stop. At each budget it intersects the combined intervals and both ordered intervals, then selects the largest original nominal demand. Width alone uses the 10% threshold. Rival and inclusive add the respective 5% loss bounds. Optional retains a nominal site that passes the rival test. Otherwise it checks the minimum over all sites, with the first index resolving ties. Reference solutions enter the loss and coverage calculations after these decisions.

The file selection_paths.csv contains one row per path. The fields ending in count, point, W, bound and loss give the query count, one-based site, relative width, loss bound and actual loss at first acceptance. Bounds, gaps and losses are fractions. For width alone, bound reports the rival value for comparison. The queries field lists the one-based sequence through the inclusive stop. Use the prefix of length count for each rule. Contact sets are counted over the direct solutions. The other_bolt_gap field is one minus the second largest bolt maximum divided by the largest, with 48 observations per bolt. The reassigned flag identifies an optional selection differing from the nominal site at the same budget.

The file selection_summary.csv gives totals for each family and overlapping subsets. Switching means more than one contact set. Near means other_bolt_gap at most 0.05. Delayed counts refer to a later first acceptance than width alone. The local output selection_times.csv measures the common decision sequence including every policy and excluding the reference calculation. For controlled timing of individual strategies use matched_cost.py.

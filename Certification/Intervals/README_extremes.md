# Candidate histories and the size of the temporal upper bound

## Inputs and execution

Use Python 3.12 with assertions enabled. From the data root run

```text
python -B Certification/Intervals/extreme_checks.py
```

The script uses the Python standard library. It reads `sample_intervals.csv` and `sample_demands.csv` next to the script, or from a directory given by `--source`. It writes four tables to the `recomputed` subdirectory next to the script. Use `--out` for a different destination. To regenerate the two input files, run `interval_boxes.py` first and point `--source` to its output directory. The [interval study](README.md) describes the random inputs and original candidate constructions.

The 960 boxes consist of 120 cases for each length from 3 to 10 samples. The two ends of the record remain distinct. The reference stress is one. Demand is one half of the sum of the powers of the half-cycle ranges, counting each full cycle twice.

## Calculation

The routine removes consecutive duplicates and monotone interior points, then searches the remaining reversals for the earliest closure. The older range closes when it does not exceed the following range. A closure at the start contributes one half cycle and removes the first reversal. A later closure contributes a full cycle and removes both ends of the older range. Consecutive remaining reversals supply the residual half cycles.

For each box the script evaluates every vertex. As demand is convex in the history, the largest vertex demand is the box maximum for each exponent. For each prefix length it also maximizes the sum of the largest ranges over the vertices. The successive unit slopes of the least concave majorant of these maxima determine the temporal upper bound. This construction uses the largest secant slope from each successive hull vertex. The same 244,800 vertices serve all eight powers. In the fifth-power comparison the starting point for minimum demand comes from the first empty running intersection. The routine takes the endpoint of the last nonempty intersection closest to the next interval, then projects forward. If all intervals intersect, a constant history in that intersection suffices.

## Tables

* `endpoint_candidates.csv` uses one row per fifth-power case, keyed by `n` and `case`. The `lower_first` and `upper_first` histories alternate endpoints in opposite orders. The latter is an additional comparison. The `farthest` history takes the endpoint farther from the mean of the interval midpoints, using the lower endpoint at a tie. Values are demands. The larger of `lower_first` and `farthest` is `best_two`. Including `upper_first` gives `best_three`. Each ratio divides the corresponding candidate or bound by the vertex maximum.
* `endpoint_summary.csv` groups these fifth-power comparisons by length and over all lengths. The suffix `_below` counts shortfalls from the vertex maximum. The field `temporal_above` counts excesses over it. Both use an absolute difference greater than 5 × 10⁻⁹ in dimensionless demand. The minimum candidate ratios and maximum envelope ratio use the unrounded values.
* `ratio_by_power.csv` gives the median and largest ratios of the temporal bound to the vertex maximum for each length and exponent. For m > 1 let p = 1 − 1/m. The column `ratio_limit` gives the smaller of 4 and the sum of (kᵖ − (k − 1)ᵖ)ᵐ over k = 1 through n − 1. For m = 1 the ratio to the maximum equals one. Each endpoint of each interval is chosen independently with equal probability, so the expected demand is the arithmetic mean over the vertices. The column `max_temporal_to_mean` gives the largest ratio of the temporal bound to this mean across boxes. The computation tests whether each such ratio is at most 4 and whether the ratio to the vertex maximum respects `ratio_limit`. Both comparisons allow a difference of 10⁻¹² in the ratio. Counts of boxes and vertices are repeated across powers.
* `three_point_ratio.csv` gives the separate three-sample construction. The three intervals are [0, 0], [0, a] and [0, 1] with a = 2^(−1/m) in `middle_upper`. All four distinct vertices enter the maximum for the exponent in that row. The upper bound divided by this maximum attains the corresponding ratio limit. These boxes are separate from the 960 random cases.

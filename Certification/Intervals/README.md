# Time-ordered bounds and candidate signals

## Running the study

Use Python 3.12.16 with NumPy 2.3.5. Run the following command from this directory. The optional destination defaults to a subdirectory named `recomputed`. Keep Python assertions enabled.

```text
python -B interval_boxes.py --out recomputed
```

All input intervals are generated in the script. The demand is one half of the sum of the fifth powers of the full stress ranges in the half-cycle list. Both the stress unit and reference stress are one. The stack discards adjacent duplicates and interior points that are not reversals. Initial and terminal half cycles have weight one half. At a tie between consecutive ranges the earlier one closes. The two ends of a block remain distinct.

## Signals and bounds

The three candidate signals follow Section 4 and the appendix of [Mell, Rey, Schoefs and Rocher (2022)](https://doi.org/10.1007/s11804-022-00300-y). This comparison applies their signal construction rules to synthetic interval sequences. All signals share the same open-block counting convention and power law. No offshore loads or fatigue life extrapolation enter this calculation.

* `nearest` starts at the endpoint of the initial interval closest to the first later interval strictly separated from it. Subsequent values are the projections of the previous values onto the current intervals. If no such later interval exists, the initial rule in Section 4 leaves the starting value unspecified. The demand field is blank and the case is excluded from the count for this signal.
* `alternating` takes the lower endpoint first, then the upper endpoint, and continues in that order.
* `farthest` uses the midpoint sequence as the nominal finite element history. It selects the endpoint farther from the mean of the entire nominal history, choosing the lower endpoint at a tie.
* `minimum` uses a backward projection from the upper endpoint of the final interval to choose the initial value, followed by forward projection. In the integer study all admissible grid histories also enter an exhaustive minimum search.
* `maximum` is the largest demand attained at a vertex of the box. Convexity makes this an exact box maximum in real arithmetic.
* `temporal` uses ordered subsequences and a concave majorant. A separate calculation maximizes each cumulative sum of the sorted range vector over the box vertices and fits the concave majorant to those maxima. The script compares the resulting slopes with those of the time-domain construction.
* `paired`, `ordered` and `weighted` are upper bounds using paired sample radii, a uniform allowance for each ordered range and endpoint weights, respectively. All three use the same midpoint history.

## Tables

* `three_samples.csv` contains the two three-sample examples. Case 1 uses [0, 2], [0, 1], [3, 4]. Case 2 uses [0, 0], [0, 3], [0, 4].
* `integer_boxes.csv` covers every product of closed intervals with endpoints in {0, 1, 2}, including points. Histories have two to six samples.
* `real_boxes.csv` covers 120 boxes for each length from three to ten. NumPy generator seed 137 produces independent standard normal lower endpoints, then widths drawn uniformly from zero to two. `sample_intervals.csv` records each interval and `sample_demands.csv` gives each result. Join these tables on length `n` and `case`. `t` starts at one. `enclosure_ratios.csv` summarizes each bound divided by the maximum for the same box over all 960 cases.
* In both summary tables, `nearest_defined` counts the cases with the required initial separation. `nearest_above` counts defined candidate demands above the minimum. `alternating_below` and `farthest_below` count demands below the maximum. `both_below` counts simultaneous shortfalls. `temporal_above` counts upper bounds exceeding the maximum. Counts use an absolute tolerance of 5 × 10⁻⁹ in dimensionless demand. Numerical comparisons of slope vectors use 2 × 10⁻¹² times one plus the largest total variation.
* `length_series.csv` uses generator seed 32817. At each length, 512 midpoint histories are cumulative sums of independent standard normal increments. The radii are exponential draws of mean 0.12, independently set to zero with probability 0.2. The table reports the median of the temporal upper bound divided by the smaller of the weighted and ordered upper bounds. This study compares bounds without a vertex search. Inequalities use a tolerance of 10⁻¹⁰ times one plus the larger target bound.

# Certified cyclic assessment of a two-beam system

## Reproduction

In an empty working copy of this directory, run

    python two_beams.py

The script requires Python 3.10 or later and NumPy. It was tested with Python 3.12.16 and NumPy 2.3.5. It constructs all inputs in memory without external downloads or random sampling. It writes five CSV files alongside the script, replacing the corresponding files on each run. Retain the supplied files separately for comparison. Run with Python assertions enabled. Floating-point residuals may vary with the linear algebra library.

## Data files

- beam_reference.csv gives one row per phase and sample count. Each row reports the direct peak, governing site, smallest bolt force, number of equilibrium contact sets, maximum force residual and largest absolute difference in stress from condensation to the active interface channels. Condensation reuses the direct masks. Its full residual is checked separately.
- beam_checkpoints.csv records every method at each tested budget. The order for correcting unbalanced states is common to every method. All eight methods use the same displacements at a given budget.
- beam_stops.csv records the first tested budget that passes the width and original loss tests. It also gives the corresponding first budgets under the width test alone and under width plus the competitor bound.
- beam_summary.csv sums costs over the eight phase paths at each resolution. The direct and screening totals are repeated for comparison. Each maximum loss in this file is the largest over eight first stops.
- two_coordinate.csv is a separate constructed two-state example. Its purpose is to test the logical sufficiency of the width test in a near tie. It does not estimate the incidence of wrong selections.

## Interpretation

Each simply supported beam has 16 equal elements. Site numbers 1 to 16 refer to the upper beam from left to right and 17 to 32 to the lower beam in the same order. The locations are the centres of the elements on their positive transverse faces. Site numbers in two_coordinate.csv are the two observation rows of that example. The two resolutions sample each of the same eight prescribed finite histories. They are dependent comparisons.

The raw centre uses predicted stress and the original energy estimate. The shifted centre subtracts half the stress correction obtained from the inverse structural stiffness applied to the full residual and halves the analytical radius. Both add the same 1e-8 MPa numerical guard. Uniform and weighted denote the maximum-radius and endpoint-weighted global root bounds. The trace suffix adds the original strict local interval where admissible. Each method selects the largest nominal fifth-power demand at its own centre. The reference stress is 100 MPa. Closed cycles have weight one and unclosed ranges have weight one half.

All ratios are fractions. Width measures the symmetric relative peak interval. Bound uses the largest upper demand including the selected site. Rival_bound excludes that site. Loss is evaluated from the direct reference. Width_pass uses a 0.10 threshold. Joint_pass and rival_pass add the corresponding loss threshold of 0.05. Demand_excess_scaled is the largest positive enclosure error over sites divided by the reference peak. Stress_excess_MPa is the largest positive stress enclosure error. Both fields are zero when there is no positive excess.

Anchors are nonlinear solves every 16 samples including both ends. Failures are unbalanced frozen-contact predictions after testing against 1e-7 N. Corrections count additional nonlinear solves at these failed states. All_queries adds the anchors. A correction changes a single state. Work is tabulated at zero corrections, multiples of eight, and each of the final eight steps through complete correction. The first tested acceptance need not equal the earliest possible acceptance at unit increments.

Rhs counts applications of an inverse active-set stiffness to a mechanical load. This includes all iterations at the anchors, the frozen-contact predictions at all other states and all correction iterations up to the reported budget. Matrices counts distinct active sets for which the script constructs and caches a dense inverse, with a fresh cache per record and algorithm. Dual_rhs counts applications of the inverse structural stiffness to residuals with unchanged states cached. Constructing fixed observation norms, building the structural inverse, counting cycles, evaluating intervals and forming reference checks are separate work. The counts do not measure elapsed time. The direct baselines start each state fully compressed (cold) or inherit the preceding equilibrium contact set (warm). Screening corrects all failed predictions using the same anchor predictor. If a full direct terminal certificate is requested, it needs one inverse structural action per state beyond its mechanical right-hand sides.

This small dense implementation uses explicit inverses to expose identical contact matrices and their reuse. It is intended to test discrete estimates. A sparse implementation would normally reuse matrix factorizations. All model geometry, material parameters, inputs and tolerances are defined in two_beams.py.


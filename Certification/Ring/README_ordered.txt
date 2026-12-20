Ordered rainflow ranges on the preloaded rings
=============================================

Run from Certification/Ring with Python and NumPy

    python ordered.py

The default input root is the directory two levels above the script. The script creates a recomputed directory beside the program. The following command selects a different input root and output directory.

    python ordered.py "/path/to/13-code-and-data" --out results

Keep assertions enabled. The calculation uses double precision. A change of numerical libraries may change the order of closely ranked queries.

Inputs under the data root
--------------------------

Code_and_Data/model_data/decision/study_inputs.json supplies six operators, their calibration loads and the 72 evaluation records. Code_and_Data/model_data/decision/algorithm.json supplies the reference stress and numerical guard. The prescribed ridge penalties in operator order are 0.01, 1, 0.01, 0.01, 0.01 and 1.

The fixed-order calculation reads Extensions/Budgets/All_budgets.csv for the three sequences. It checks the recomputed demands against reference_D in Code_and_Data/reference_data/decision/histories for each record. The online calculation runs first and uses only its acquired equilibria for corrections. It computes direct reference demands after ranking and stopping for each path.

The program applies to the supplied 33-sample ring histories with 384 sites. In these histories no two consecutive values of the stress centre coincide. The first and last loads are identical and share a correction. Each path has 32 queryable states. The reported query totals exclude the 27 calibration states per operator.

Interval methods
----------------

The original nominal demand selects the site for every method. The fifth-power cost uses all full ranges and retains the terminal half cycles. The ordered vector contains each full range twice, each half range once and enough trailing zeros for 32 entries. The program divides ranges and radii by the reference stress. The upper bound includes the allowance at every padded zero.

root                    Uniform root bound at the original centre
ordered                 Ordered-range bound at the original centre
shifted_ordered         Ordered-range bound at the translated centre
combined                Intersection of weighted root and valid local bounds at both centres
add_original            Combined intersected with ordered
add_shifted             Combined intersected with shifted_ordered
add_both                Combined intersected with both ordered-range intervals

All rules require a relative peak width at most 0.10 and a loss bound at most 0.05. The inclusive rule uses the largest upper bound across all sites. The rival rule omits the selected site from that maximum. Within a method the rules follow identical rankings up to the first stop. The script saves the first rival pass and continues the same sequence to the first inclusive pass.

Output files
------------

ordered_stops.csv contains one row per path, order and interval method. The order field uses uniform, residual and goal for bisection, residual priority and cycle weighting. The masks field counts equilibrium contact sets on the path. The comparisons field counts all 33 budgets times 384 sites. The outside field counts site intervals excluding either the newly computed or the archived reference. The inclusive and rival fields give the number of queries at first acceptance. The suffixes width, bound, loss and site identify peak width, certified loss, actual loss and the selected site at that stop.

ordered_summary.csv sums the first stops for each order, method and decision rule. Earlier, same and later compare each path with combined for the same order and rule. Switched_queries sums queries on the 35 paths with multiple contact sets. Zero_bound counts paths with a certified loss of zero. Max_loss is the largest observed loss among the 72 first stops.

ordered_online.csv records each online stopping decision for combined and add_both under cycle weighting. The order column lists the one-based query indices in sequence. The outside column refers to the 384 terminal intervals. Each decision supplies a one-based site index and its realized loss.

The rank tests compare each of the two ordered vectors with the ordered direct reference at every fixed budget. The script checks inclusion of the demand intervals against both references without adding a comparison tolerance. It uses a relative allowance of 1e-12 for algebraic identities and interval containment checks and an absolute allowance of 1e-11 in comparisons of realized and bounded loss. Width and loss columns are fractions.


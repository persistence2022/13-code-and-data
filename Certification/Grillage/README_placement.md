# Grillage placement decisions and computational work

## Reproduction

From the data directory, run the following command with assertions enabled.

```sh
python -B Certification/Grillage/placement_work.py --repeats 4
```

The calculation uses Python 3.12.16 and NumPy 2.3.5. Importing `grillage.py` first sets the BLAS and OpenMP thread counts to one. The program reads `model.json` and uses the mechanical and counting routines in `grillage.py` and the loading and recount routines in `modes.py`. It generates all bounds and decisions from the model inputs. The default output directory is `Certification/Grillage/computed_placement`. Use `--out PATH` to choose a different directory. With `--repeats 0`, the program computes the four deterministic tables only.

## Records and decisions

The force histories and normalisation follow `README_modes.md`. Each of the four sweeps combines one shape with one pair of orientations. The quadratic and saddle shapes each use 129 samples at 0° and 180° in one sweep and 33 samples at 90° and 270° in another. The sample count includes the closing point, which shares the first mechanical state. The main grid consists of 81 values of c from 0 to 0.400 in steps of 0.005. The 129-sample quadratic sweep also evaluates 0.294 and 0.296 separately.

Each decision uses the same 24 original records and the two 24 kN records for that coefficient alone. At c = 0 the additional pair duplicates two of the original records. A set of installed rods covers a record if at least one member retains a fraction of the maximum fifth-power demand at or above the target. The reporting rod can vary across records. The main target is 0.95. A sensitivity calculation uses 0.96 with the same intervals. The peak-width criterion used in the stopping study plays no role in these decisions.

For demand intervals [Lᵢ, Uᵢ], rod i has lower retention min(1, Lᵢ / maxⱼ≠ᵢ Uⱼ) and upper retention min(1, Uᵢ / maxⱼ Lⱼ). A zero denominator gives one. The calculation tests all 255 nonempty installations. The necessary test uses the upper retention bounds and the sufficient test uses the lower bounds. The two minimum sizes bracket the true size. Equality identifies the count. A unique minimum follows when the counts agree and exactly one set passes the necessary test at that size.

## Computation by method

Each interval method starts with the same two linear solves per mechanical state. The first assumes all pads are compressed. The second uses the pad set inferred from the first. The local construction intersects the weighted and ordered bounds with the local range bounds when the counting decisions are resolved. Calculations include a stress guard of 10⁻⁸ MPa.

| Method | Calculation |
| --- | --- |
| `base` | Intersect local bounds at the predicted and translated stress histories. |
| `project` | Add the projection lower bound for the translated intervals to `base`. |
| `time` | Add the temporal upper bound for the translated intervals to `project`. |
| `secant` | Add the local bounds at the secant centre to `base`. |
| `secant_project` | Add the projection lower bound for the secant intervals to `secant`. |
| `combined` | Add the temporal upper bound for the secant intervals to `secant_project`. |
| `one` | On each added record, solve for equilibrium at the failed state with largest structural dual residual norm. Take the first in a tie. |
| `midpoint` | On each added record, apply one simultaneous linear update to every failed state. |
| `cache` | Solve each state to equilibrium using the preceding pad set as a starting guess and count the resulting histories directly. The first guess has all pads compressed. |

A state fails if its initial Euclidean residual norm exceeds 10⁻⁷ N. Both `one` and `midpoint` keep the original 24 records at `base`. When a record changes, both methods intersect the original two-centre demand bounds with the two-centre bounds recomputed for the changed history. Unchanged states retain their stresses, residuals and inverse actions. The update at a failed state is u ← u − (Ar + Br)/2, where r is the internal force minus the applied force, B is the inverse structural stiffness including rods and A is the inverse with all pads compressed. The first two-centre evaluation supplies Br and the first prediction supplies the cached matrix A. Each update adds one action Ar, one residual evaluation and one action of B on the new residual. It changes the predictor without an equilibrium iteration.

The `cache` calculation uses the same equilibrium tolerance and has no interval construction. It stores its demands as identical lower and upper entries. The separate reference enumerates all 256 pad sets after static condensation, checks equilibrium at 10⁻⁷ N, and recounts finite histories using a reversal list. The recount tolerances are 10⁻⁹ relative and 10⁻¹⁴ absolute. Demand and retention containment checks use absolute tolerances of 10⁻¹¹ and 10⁻⁹, respectively. The target comparisons use inclusive inequalities without tolerance.

## Scope of timing

One timed sweep runs a single method at the 0.95 target for all 81 main coefficients in a family. Each method independently generates the loads and computes the 24 common records once, then generates and computes the 162 added records. Each of the 186 records starts with an empty inverse cache. The common records contain 1,920 mechanical states. Added records contribute 20,736 states for 129 samples or 5,184 states for 33 samples. Time includes load generation, local operator setup, mechanics, response evaluation, retention, work counters and installation search. The model matrices and mask list are assembled once at import. Imports, file operations, the enumerated reference, the two supplementary coefficients and the sensitivity calculation are outside the timer.

One untimed pass computes all decisions before the timed repetitions. The archived timing experiment uses four repetitions. The family and method orders rotate. The program checks each timed sweep against the untimed decisions and work counts. For a family, use the median of its repeated elapsed times. For an aggregate over four sweeps, sum the four times for a given method within each repetition before taking the median. Elapsed times depend on the host and its load.

## Tables

- `placement_bounds.csv` has one row per rod on each of 676 records. The 24 common records occur once. The remaining 652 rows per rod represent two records at each of 326 coefficients across the four families. The record key comprises shape, grid, sample count, amplitude in kN, angle in degrees and c. Rod numbers start at one. The field `demand` is the enumerated reference. Method suffixes `_L` and `_U` denote demand endpoints, while `_lower` and `_upper` denote retention endpoints. The record counts `queries` for `one` and `updates` for `midpoint` repeat on each rod. Count each record once when summing these fields.
- `placement_decisions.csv` gives the reference minimum size and all corresponding rod sets, then the necessary and sufficient minima and sets for each method, target and coefficient. An empty sufficient count indicates that no set passed. A value of one in `unique` indicates a certified unique minimum for an interval method or a single direct optimum for `cache`. Read rod sets as text. Hyphens separate rods and vertical bars separate sets.
- `placement_totals.csv` gives counts of identified sizes and unique installations out of 81 for each family, target and method. Extra coefficients are excluded.
- `placement_cost.csv` gives work per timed sweep. The fields `records` and `states` include the common records. The field `linear_solves` counts mechanical right-hand sides, including applications of cached inverses. The field `inverses` counts newly formed pad-set inverses. The field `equilibrium_states` counts states passed to the equilibrium routine. The field `residuals` counts state residual evaluations, including those within equilibrium iterations. The fields `inverse_actions` and `output_actions` count inverse applications to residuals and output rows used to build the stress radii, respectively. The field `updates` counts linear midpoint updates. The last four fields count individual rod histories processed by the local, projection, temporal and direct calculations. These operations have different costs.
- `placement_times.csv` gives wall time in seconds per family, method and repetition. The hardware and software environment determine the measured values.

## Selective evaluation

Run the paired comparison separately on the same machine. It uses the 129-sample quadratic family at 0 and 180 degrees, 81 main-grid coefficients and a retention target of 0.95.

    python -B Certification/Grillage/selective.py --repeats 4

The program imports the routines in placement_work.py and computes each method from the loads. For each coefficient, the selective method retains the stress intervals used by the secant projection. It first tests whether the minimum count is known and a single installation of that size is guaranteed. When competitors remain, it finds records for which every competitor has the same single eligible rod. It chooses the smallest upper retention among such pairs, with ties broken by record and rod. Only that rod receives a temporal upper bound. A case remains open if the required conditions fail or the new endpoint does not remove all competitors. The calculation does not use the reference solution to choose the pair.

The output directory defaults to computed_placement. The rows of selective_calls.csv give the coefficient, one-based record and rod, orientation, competing and guaranteed installations and retention bounds before and after evaluation. The two appended records have indices 25 and 26. The paired measurements in selective_times.csv include load generation, mechanical work, interval calculations and installation tests. The five procedures each run once before timing. The order reverses within a pair of sweeps and rotates between pairs. Compare measurements within this experiment. The separate nine-method experiment also covers the other three families.

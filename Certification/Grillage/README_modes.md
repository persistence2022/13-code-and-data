# Spatial redistribution of the grillage loads

## Running the calculation

Use Python 3.12.16 and NumPy 2.3.5 with assertions enabled. From the data root run

```sh
python -B Certification/Grillage/modes.py
```

The program reads `model.json` and uses `grillage.py` in this directory. It sets one BLAS thread and writes three CSV tables to `computed_modes`. Pass `--out PATH` to choose another directory. The input files alone suffice to regenerate the tables. No precomputed equilibrium or retention table is required.

## Force distribution and comparison units

Each calculation starts from the original 24 records. These are 12 force histories with 33 and 129 samples, including the repeated terminal sample. Two records are appended for each shape and coefficient. Both added records have nodal scale 24 kN. One sweep uses 129 samples at 0° and 180°. A separate sweep uses 33 samples at 90° and 270°. Each point tests exactly 26 records, with no accumulation of added records from other coefficients, shapes or sweeps. At zero coefficient, the added records repeat two original records.

At a node with indices i and j, let X = (i − 2)/2 and Y = (j − 1.5)/1.5. At phase t = 2πs/(N − 1) add 24000 c φ(X,Y) sin(t) N to the nodal vertical force. The shapes are `quadratic` with φ = 2X² − 1 and `saddle` with φ = XY. Each shape sums to zero over all nodes and has zero first moments with respect to both axes. The nodal forces change without changing the resultant force or either moment. Each sweep uses c = 0, 0.005, …, 0.400. The quadratic shape and the illustrative coefficient 0.295 in the 129-sample sweep were selected by exploration. The neighbouring values 0.294 and 0.296 are supplementary cases for this sweep only. The saddle shape uses the same main grid. For the second pair of orientations the grid and decision threshold were fixed before calculation. Counts describe these grids and share the 24 original records.

## Decision and comparison methods

The target is at least 95% of the maximum fifth-power demand across all eight rods. Each record may use a different reporting rod within the installed set. This study tests retention alone. The 10% peak-width condition in the joint stopping tests is separate.

For each record and each rod the lower retention estimate is one minus its strongest-rival loss bound. The upper estimate is the smaller of unity and the rod's upper demand divided by the maximum lower demand, or unity if that denominator vanishes. Each record defines two sets. Rods with an upper estimate at least 0.95 are possible. Rods with a lower estimate at least 0.95 are sufficient. The code tests all 255 nonempty installations. A candidate passes the necessary test if it intersects the possible set for every record. It passes the sufficient test if it intersects the sufficient set for every record. A minimum installation is certified as unique when the smallest counts agree and just one installation of that size passes the necessary test. The direct solution identifies every minimum by using reference retention in both tests.

All methods share the same initial predictions, with a fully compressed solve and a second linear solve for the inferred pad set at each distinct sample. The first and last samples share their mechanical state and enter the finite rainflow count separately.

| Key | Construction |
| --- | --- |
| `base` | Intersect weighted, ordered and resolved local bounds at the original and translated centres. |
| `project` | Add the lower demand from projection at the translated centre to the base intervals. |
| `time` | Add the upper envelope at the translated centre to the projection calculation. |
| `secant` | Intersect the base intervals with weighted, ordered and resolved local bounds at the secant centre. |
| `combined` | Add the projection and temporal envelope at the secant centre to the secant construction. |
| `one` | Keep the 24 original base calculations. On each added record, correct at most one sample. Among samples with Euclidean residual above 10⁻⁷ N, correct the one with largest initial structural dual norm, taking the first in a tie. Intersect the base demand intervals before and after correction. |

The direct reference enumerates all 256 pad sets at each distinct sample after condensation to the eight rod coordinates. The code checks Euclidean equilibrium residuals below 10⁻⁷ N and recounts finite histories using the first admissible closure in the ordered list of reversals. The demand comparison with this recount uses relative tolerance 10⁻⁹ and absolute tolerance 10⁻¹⁴. Stress radii include a guard of 10⁻⁸ MPa. Numerical containment checks allow absolute discrepancies of 10⁻¹¹ in demand and 10⁻⁹ in retention. The decision inequalities use the specified 0.95 threshold directly.

## Data tables

- `mode_scan.csv` gives one row for each tested pair of added records. Keys are `shape`, `samples`, `angle_a`, `angle_b`, `grid` and `c`. The angles are in degrees. The `main` grid has 81 coefficients per shape and orientation pair. The two `extra` values do not enter summary counts. The fractions `retention_a` and `retention_b` give the larger direct retention of rods 2 and 6 on the corresponding added record. The columns `minimum` and `rods` give the minimum count and all minimum installations from the direct solution. For each method, `_min` and `_max` give the smallest cardinalities passing the necessary and sufficient tests. The upper count is blank when no set passes the sufficient test. The fields `_possible` and `_sufficient` list the respective minimum sets, with hyphens between rod labels and a vertical bar between sets. Read these fields as text. A value of one in `_unique` indicates certified uniqueness.
- `mode_summary.csv` aggregates the main grid by shape, sample count, paired orientations and method. The column `count_identified` reports the number of coefficients with equal lower and upper counts. The column `unique_identified` also requires a unique minimum installation to be certified.
- `mode_sites.csv` gives one row per rod on each record. The original 24 records appear once with `shape=original` and `grid=common`. Join each added record to the scan by shape, sample count, grid, coefficient and its orientation. The angle is in degrees and the nodal force scale is in kN. Rod numbers and corrected sample indices start at one. The fields `demand` and `retention` refer to direct equilibrium. The method suffixes `_lower` and `_upper` give retention bounds as fractions. Record-level fields repeated on all eight rods are `contact_sets` for the number of distinct reference pad sets, `unbalanced` for the number of initial residual failures and `corrected_sample` for the sample corrected by the one-query method, or zero for no correction. The fields ending in `_width` repeat the relative peak width on each record. For the indicated method, let L and U be the largest lower and upper demand endpoints across the eight sites. Width is 2(U − L)/(U + L). The placement tests use retention alone.

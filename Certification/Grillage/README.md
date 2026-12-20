# Beam grillage with eight anchors

The model uses a 5 by 4 grid of Euler–Bernoulli beams, one vertical displacement and two scaled slopes per joint, eight linear rods and eight unilateral pads. Input parameters are in `model.json`. The functions `grid` and `loads` in `grillage.py` assemble the stiffness and generate the forces. Units are N, mm and MPa unless identified otherwise. Anchor labels start at 1 and the grid coordinates (i,j) start at zero. The first and last samples coincide in equilibrium and remain distinct in the finite rainflow record.

## Running the study

Run in this directory with Python 3.12.16 and NumPy 2.3.5. The example uses one BLAS thread. The scripts require no other packages.

```
python -B grillage.py
python -B placement.py
```

Both scripts write to `computed` by default. Pass the same `--out PATH` to choose another output directory. The default cost comparison uses five sweeps after warmup. `--repeats 1 --skip-memory` on the first command shortens the run and omits the memory column. Timings and allocation peaks are platform dependent. The published runs used one thread on a Core i9-14900KF.

## Mechanical solution and decisions

The 12 prescribed force histories combine three scales and four orientations. Each is sampled at 33 and 129 points. The 24 records contain 1,920 equilibrium positions after sharing the repeated endpoints. The independent equilibrium reference enumerates all 256 pad masks after condensation to the eight anchor coordinates. No training data are needed.

- `warm` starts each equilibrium with the previous pad set and solves each linear system afresh. `cache` reuses the inverse associated with each set encountered within the record.
- `residual`, `base`, `time` and `combined` all solve first with all pads compressed, then freeze the inferred set and solve again at the same load. The strict residual policy corrects every state exceeding the Euclidean tolerance. The other three policies correct these states in descending order of their initial structural dual residual norm, stopping when both the width and rival criteria pass.
- `base` uses the original and translated centres with endpoint weighting, ordered ranges and any valid local bounds. `time` adds the interval projection and temporal envelope at the translated centre. `combined` uses the projection and envelope at the secant centre, intersecting them with the basic bounds at all three centres. All sites are included in the peak even if a subset is available for inspection.
- Site decisions use nominal demand, translated nominal demand, the largest lower endpoint or the smallest rival loss bound. Ties use the lowest eligible index. The access sets are rod 1, rods 1–4 and all eight rods. A subsequent placement calculation considers all nonempty installed sets. Each record may use a different installed rod.

## Data dictionary

All widths, losses, risks and retention values are fractions. Demand is a dimensionless fifth-power sum. Each result file can be reconstructed from the two programs and the parameter file.

| File | Interpretation |
|---|---|
| `reference.csv` | Each record's number of contact sets, minimum count of compressed pads, minimum stress, governing rod and eight reference demands. |
| `selection.csv` | Each record, output rule, access set and site policy. The five fields beginning with `width_` describe the first width pass, including `width_width` for the width itself. Unprefixed fields describe first joint acceptance or the final budget if `accepted` is zero. Risk is an upper bound on loss. `best_possible_loss` is the smallest actual loss among eligible sites. |
| `cost.csv` | Work for unrestricted nominal choice. Queries count direct equilibrium calls or corrections. Mechanical right-hand sides include the prediction solves. Each cached inverse construction counts as one factorization. Residual actions include initial ranking and all block assessments. Observation actions count applications for the dual norms. The peak bytes traced in a separate pass cover allocations visible to Python during one record, excluding pre-existing arrays and untracked native storage. |
| `timing.csv` | Elapsed seconds per record and method. The total includes per-record setup through terminal certification. The nested `bound_s` includes response bounds and residual evaluation. Assembly, force generation, access-set comparisons, reference calculations and allocation tracing are separate. Sum over records within each sweep, then take the median of the five sums. |
| `retention.csv` | Before any correction, the peak width and bounds on the fraction retained by each rod, alongside the reference fraction. |
| `placement.csv` | Before correction, hyphen-separated anchor labels identify the installed set. Positive counts records with a certified choice, negative counts those on which every member is provably below the target, and undecided counts the rest. Joint additionally requires the width criterion. Actual counts records that meet retention according to direct equilibrium. The three minima are over records after taking the best available member for each quantity. |

For a single site j the lower retention estimate is one minus the rival loss bound. The upper estimate is the smaller of one and its demand upper endpoint divided by the largest demand lower endpoint, or one when that denominator vanishes. A set earns a positive decision when any member has lower retention of at least 0.95. A negative decision requires the largest upper retention among installed members to be strictly below 0.95.

Static condensation and contact-set reuse on the preloaded strip
================================================================

Reproduction
------------
Use Python 3.12 with NumPy 2.3.5. The reference run used CPython 3.12.16,
OpenBLAS 0.3.30, Windows 11 and an Intel Core i9-14900KF. The program sets
the principal BLAS and OpenMP thread limits to one before importing NumPy.
Run in a fresh Python process.

    python strip_comparison.py
    python strip_comparison.py --root .. --out recomputed --repeats 10

The input root must contain Code_and_Data. With no arguments the root is
the parent of Strip. Alternatively, pass the repository root explicitly.
The script reads JSON and performs the calculations directly in NumPy.
MATLAB, Abaqus and network access are unnecessary for this comparison.
The published tables are in results. The default command writes to
recomputed, leaving results unchanged. Using a new output path avoids
replacing files from earlier calculations.

Inputs relative to Code_and_Data
---------------------------------
models/engineering/models/contact/engineering_protocol.json defines the
training grid, candidate penalties, path order, normalization, solver
tolerance, comparison guard and primary decision thresholds.
reference_data/engineering/contact/results/finite_element_operators.json
contains K, G, B, C, the preload vector and spring stiffnesses. In this same
directory, history_<family>_<N>.json supplies only Q to the solvers. Its
U, S and D fields are held out for numerical comparison. The initial_stress
field of ablation_<family>_<N>_learned_contact.json is also reserved for
comparison. Each of the three prescribed families contributes 65 and
129 endpoints in that order. The final endpoint duplicates the first and
is restored for rainflow counting. The 576 state evaluations represent
384 distinct loads. No state is copied from another history.

Equilibrium and condensation
----------------------------
Let c be the 65 independent vertical foundation coordinates selected by G,
r the remaining 1,104 coordinates and z the three loads followed by one.
With F = [B, fpre], form H = Krr^(-1) Krc and L = Krr^(-1) Fr by one
linear solve with 69 right-hand sides. Then u_r = L z - H v with v = u_c.
For compressed set I, solve

    (Kcc - Kcr H + diag(kc * I)) v = (Fc - Kcr L) z.

A candidate is consistent when the negative entries of v coincide with I.
Otherwise replace I by those entries and repeat. The code stops with an
error after 80 unsuccessful iterations. This undamped iteration stabilized
for all reported loads. A more general model may require globalization.
Every accepted equilibrium is checked in all 1,169 free coordinates.
The largest absolute residual per solved state must be at most 1e-7 N.
The learned_defer variant can retain an approximate prediction guarded by
a decision certificate. Its residual remains part of that certificate.

Compared procedures
-------------------
cold starts every load with an empty compressed set.
warm starts each history with the empty set and uses the previous
equilibrium set thereafter.
warm_cache uses the same initial sets and stores the four-column map from
z to v for each visited mask, including intermediate masks. Within a timed
sweep, each method starts with its own empty cache. It can reuse maps
across the six histories on this single operator.

Both learned variants first solve 27 cold calibration states. Leave-one-out
validation uses all 1,169 displacement coordinates, unpenalized affine
terms, and 24 normalized positive hinges. The affine centering, scales
and sector knots are refitted on every fold. Both variants select ridge
penalty 1. The final fit retains only the coordinates needed to predict
contact. For each load, the corresponding fixed-set equilibrium gives the
initial approximation. Both procedures cache the four-column maps described
above and start any correction from the negative coordinates of this
initial approximation. Each method is fitted once per six-history sweep.
Calibration masks are not transferred to the evaluation cache.

learned_screen retains every prediction with a full residual infinity norm
at most 1e-7 N and corrects every other prediction. The terminal decision
is checked once per history.
learned_defer also sets aside the single smallest residual among those
failing the screen in each history. The first certificate tests the history
with this one additional approximation. On failure the remaining state is
solved and the history is certified again. This one-state comparison is
exploratory. It tests the role of location-sensitive bounds on these six
known histories and was developed after examining the original results.

Certificate
-----------
Use the energy norm of the residual induced by K inverse and multiply by
each observation's dual norm. The implementation precomputes the dense
compliance for this modest problem. This memory cost precludes assuming
the same implementation scales to much larger systems. Add 1e-8 MPa to
each stress radius. At all 95 sites count full ranges with residual half
cycles at a fixed origin, using 100 MPa and exponents 3 and 5. Bound the
root of demand by the global seminorm radius with weight (N-1)/2. If the
fifth-power gate fails, intersect with interval sums at every site where
all increment signs and stack comparisons are strict. Accept at relative
peak width <= 0.10 and selected-site loss bound <= 0.05. The first maximum
of the predicted demand defines the selected site. Computation of the
root bound precedes local refinement for every method. The third power
is reported separately and does not determine the stop.

Tables and timing
-----------------
One untimed sweep precedes ten sweeps in a cyclically shifted order, so
each method occupies each position twice. The unit of a repeat is the sum
over six histories on one operator. Timing uses perf_counter. Setup starts
from parsed input arrays and includes operator preparation, condensation
and compliance/dual setup. Wall times exclude input/output and reference
comparisons. Timing and counts are specific to this NumPy implementation.
The original MATLAB timings use other solvers, libraries and thread counts.
Absolute times also vary with host load. Compare paired runs within this
experiment. The repeated measurements describe timing variation only.

By_history.csv reports individual evaluations. states omits the closing
duplicate. active_set_calls counts equilibrium requests after any screening.
candidate_evaluations includes fixed-mask predictions, correction iterates
and cache hits. factorizations counts 65 by 65 dense linear solves. A cache
miss uses four right-hand sides per factorization, compared with one for
uncached solves. rhs_columns includes these columns, excluding multiplication
of a cached map by z. map_hits counts saved factorizations. screened_states
counts initial residual checks and retained_states includes approved deferred
states. certificates is the number of whole-history checks. deferred_index
is one-based. trial_ fields refer to the first decision, before any rollback.
global fields precede local intersection. valid_local counts successful
strict traces when the global gate fails, and is zero when refinement is
skipped. The final max_residual_N includes retained approximations whereas
exact_max_residual_N excludes a deferred, certified prediction. Other
dimensional columns use mm, MPa, N and seconds as indicated. Relative errors,
widths and losses are fractions. peak_normalized_m*_diff divides the maximum
absolute demand discrepancy over all sites by the reference peak. Reference
demand exclusions are counted without comparison tolerance.

Timings.csv aggregates each matched sweep. solve_s includes prediction,
screening and reconstruction as applicable. terminal_s includes all
certificates and any failed first assessment. online_s adds solve_s and
terminal_s. total_s also includes calibration and fitting. total_with_setup_s
adds the common setup once per method. The sum of these timed components
omits minor loop bookkeeping. Setup.csv records shared preprocessing time,
calibration counts and selected penalty. The two learned methods repeat the
same calibration separately and are charged their respective measured
times. Setup.csv reports the common numerical calibration characteristics
once per repeat. The 132 calibration factorizations and 27 calibration loads
are separate from online counts. Summary.csv reports operation counts and
the minimum, median and maximum of each time over the full sweeps.

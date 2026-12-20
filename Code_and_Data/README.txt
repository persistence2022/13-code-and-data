MECHANICAL MODELS AND REFERENCE FIELDS

Start MATLAB in this directory and call run_research.
MATLAB R2024b with Signal Processing Toolbox and Python 3 with NumPy and pandas
are required. Figure PDF export additionally requires pypdf in the Python
environment selected by RESEARCH_PYTHON. New geometrically nonlinear two-plate continuum solutions require
Abaqus/Standard 2025. The certified Q4 strip is assembled and solved in MATLAB. Executables are supplied by the user's installation.

Set RESEARCH_PYTHON, RESEARCH_MATLAB and RESEARCH_ABAQUS or edit
research_config.json. RESEARCH_OUTPUT_ROOT selects a separate output directory.
The default is results/. The MATLAB entry uses its own executable by default.

  setenv('RESEARCH_PYTHON','full/path/to/python.exe')
  run_research

models/ contains numerical programs. model_data/ contains prescribed inputs.
Descriptive provenance is separated in design_description.json. algorithm.json
states the computation parameters and explicitly checked design contract.
Changed inputs define a separate analysis condition and require corresponding
reference comparisons.
reference_data/ contains model-generated scientific results for comparison.
scripts/ contains independent calculations and the execution controller.
New results never replace reference_data/.

COMMANDS

run_research('verify')
Independently checks supplied data. It enumerates active contact masks, recomputes
fixed-point rainflow demand, checks all saved stopping conditions, and compares
event-polynomial intersections. The phase-amplitude module independently checks
the declared load formula and recomputes 216 prescribed sample cells covering all
72 operator-phase combinations, including finite and periodic counting.
Continuum checks recompute 720 fixed-point histories and 1575 common-layer
histories. The engineering module independently assembles the Q4 stiffness and
checks both finite-element studies, their material bounds and stopping decisions. Verification does not retrain maps or start a new Abaqus solution.

run_research('compute','decision')
Uses complete results only when input, code, configuration and reference-data
fingerprints match. A first invocation checks supplied results before reuse.
An interrupted matching calculation resumes its missing cases. Completed
training maps and cases are retained. Changed numerical artifacts are rejected.

run_research('reproduce','decision')
Solves six sets of 27 calibration states, refits the maps and executes uniform,
residual and goal-aware sampling on 72 prescribed paths. Complete reference
histories are solved after the policies. The specified goal weight is alpha=8.
Development inputs and parameter-selection outcomes are supplied separately.
Exported scientific values are compared with the supplied reference data.

run_research('reproduce','mechanism')
Recomputes 34 complete amplitude-event analyses on [0.01,1.2]: endpoint contact
partitions, material rainflow partitions, demand polynomials and upper envelopes.

run_research('reproduce','parameter')
Recomputes the full 4392-cell phase-amplitude grid, all material demands under
the specified finite-block convention, and the secondary periodic comparison.
The calculation generates figure data and independent numerical samples.
Saved numerical arrays are compared with the reference calculations.
These sampled maps complement the complete one-dimensional event analyses.

run_research('reproduce','engineering')
Reassembles the plane-stress flange with 1169 free displacement components and
95 fixed stress observations. Both prescribed studies include 27 calibration
equilibria, three path families, 65 and 129 endpoints, three tolerance pairs and
three allocation policies. The learned-contact study also includes predictor
comparisons and the 329/1169/2521-component mesh family. The raw study retains
the complete initial transfer outcomes. See models/engineering/README.txt.

run_research('reproduce','continuum')
Recomputes finite-block material demand, paired normal-contact controls, and the
through-thickness mean/linear stress projection from supplied extracted fields.
This performs response analysis and does not invoke the FE solver.

run_research('reproduce')
Runs all five modules above in new output directories.

run_research('figures')
Regenerates editable MATLAB FIG and vector PDF/EMF figures from supplied data.
A specific module can be selected with the second argument.

run_research('fe_inputs','continuum')
Reconstructs all eight input decks and compares them byte for byte with supplied
inputs, without invoking Abaqus. Exact saved mesh spacing is retained.

run_research('fe_compute','continuum')
Explicitly starts eight new continuum solutions. Five unilateral cases use
h=4 mm/65 endpoints, h=2 mm/65 and 129 endpoints, h=4/3 mm/65 endpoints and
h=1 mm/65 endpoints. Three no-separation controls match the 65-endpoint
h=2, h=4/3 and h=1 mm meshes. Each job requests 2 CPUs and 2048 MB.
Standard response extraction and seven native-thickness extractions precede
material-demand, contact-law and thickness-profile analysis.

MATHEMATICAL AND CONFIGURATION CONVENTIONS

Primary demand is defined on a specified finite loading block. All residual
half cycles retain weight 0.5. Identical first and last loads support a periodic
displacement-correction interpolant. They do not make finite-block rainflow
invariant to a cyclic change of origin. The separate periodic calculation rotates
each closed material history to a global maximum and checks the resulting demand
against global-minimum origins and repeated-block increments.

Decision conditions fixed by this implementation are 33 closed load endpoints,
exponents [3,5], exponent-five stopping, 1e-7 N equilibrium tolerance, relative
demand width 0.10 and selection loss 0.05, with checks after every unique query and two computation threads.
Incompatible changes to their configuration fields fail explicitly. The demand
scale is 108.22536130248884 MPa for the eight-coordinate model and 100 MPa for the
finite-element strip and continuum histories. Point identity is fixed by material index or physical coordinate.

Full query budget does not override a failed certificate. Such a path returns
accepted=false and full_budget_unresolved. This includes cases where a positive
numerical guard prevents a relative certificate at zero demand. Nonclosed loads
are rejected before deployment. Cache metadata and decision training/case MAT files use
same-directory temporary writes followed by replacement. Verification preserves
a matching computed-results cache and its measured timing files. A completed cache must
contain a nonempty numerical artifact inventory.

COMPUTATIONAL COST

The short-history rainflow kernel preserves the ordered five public rainflow
columns for its supported branch and delegates plateaus or unsupported input
forms to the public MATLAB function. Paired timing tables contain three complete
216-policy sweeps per implementation, with untimed warmup and two MATLAB threads.
Calibration and file I/O are excluded from these online times.
The paired median speedup is 3.2028247555. Individual paired totals are supplied.
Figures distinguish mean component cost from repeated total measurements.
Scientific query decisions and demands are unchanged by this implementation
choice. Timing describes the stated hardware and execution conditions.

DATA ORIGIN

Responses are generated by the included discrete operators or idealized FE
models. The continuum dataset retains exterior and mid-plane discretization
comparisons separately. The no-separation condition acts during pretension as
well as external loading. Stored locked states enter the paired comparison.
Thickness projection residuals are retained explicitly. Mid-plane stress is
not identified with membrane stress.

EXECUTION ENGINES AND RELOCATION

The unified entry is executed in MATLAB. The verify command invokes independent
Python calculations. It does not execute the MATLAB model solvers. The decision,
mechanism and parameter reproduce commands execute the MATLAB numerical models
and then invoke independent Python comparisons. Continuum reproduce evaluates
the supplied FE fields with Python. The fe_inputs command constructs the eight
input decks with Python. The explicit fe_compute command uses Windows PowerShell
to launch the configured Abaqus installation and its ODB extraction environment.

Copy the complete Code_and_Data directory to a location of your choice. Set the
executable environment variables for that machine, start MATLAB in the copied
directory and use run_research. A new RESEARCH_OUTPUT_ROOT provides an independent
calculation with its own cache. No installed runtime is bundled. Scientific input,
source-code and reference-data fingerprints are checked before cached reuse.
The supplied dependency evidence distinguishes the tested environment from
software required only for explicit new continuum solutions.

ADDITIONAL COUNTING CHECKS AND MEASUREMENT

Analysis_Code/verify_rainflow_equivalence.m compares every ordered public
rainflow output column over 147591 finite-alphabet histories and five floating
point cases. Pass the Code_and_Data path as codeRoot and an independent writable
path as outputRoot. With no codeRoot argument, the directory is resolved beside
Analysis_Code.

  verify_rainflow_equivalence(codeRoot, outputRoot)

Analysis_Code/benchmark_rainflow.m runs three paired sweeps of 72 paths and three
policies. Calibration, fitting, warmups, comparisons and file operations remain
outside online timers. Each implementation uses a fresh local copy and the
supplied Code_and_Data remains read only.

  benchmark_rainflow(codeRoot, outputRoot)
  benchmark_rainflow(codeRoot, outputRoot, 'Smoke', true)

Smoke evaluates one operator, one path and one pair. Complete timing comparisons
use the default three-pair population. Scientific output equivalence is checked
after each complete pair.

CONTINUUM COORDINATE AND FIGURE CONVENTIONS

Element faces define area-weighted distributing coupling. The loaded upper
plate retains its in-plane datum constraints and free axial and out-of-plane
bending response. Equivalent nodal normal tractions reproduce the specified
resultant force and moments. Physical coordinates and grid indices preserve
material pairing across the mesh family, including the fractional 4/3 mm mesh
whose ODB coordinates are stored in single precision. Canonical material-site
numbering sorts x before y consistently in the demand and normal-constraint
figures.

COMPLETE DIRECT AND ADAPTIVE COST

reference_data/decision/complete_cost_paths.csv retains three measurements of
all 72 ring paths under direct, uniform, residual and goal methods.
complete_cost_calibration.csv retains calibration and fitting separately.
Direct calculation includes 32 distinct equilibrium states and one terminal
certificate. Adaptive online work includes every prediction, nonlinear query,
residual, counting, certificate, allocation and correction step.

  addpath(fullfile(pwd,'models','decision'))
  measure_complete_ring_cost(pwd,newTimingOutput)

For the Q4 strip, the engineering module supplies an explicit timing operation.
Pause other production solvers when measuring cost. Use an empty output location
to obtain new isolated operator-setup and calibration times.

  addpath(fullfile(pwd,'models','engineering'))
  run_engineering('timing','contact',newTimingOutput)

Scientific arrays for the strip are stored under reference_data/engineering/raw
and reference_data/engineering/contact. Each retains history and policy JSON,
operator matrices, the mesh history array and scientific summary tables.
Solver-cache MAT files that can be regenerated are omitted. The figure entry
uses the supplied JSON and scientific history arrays directly.

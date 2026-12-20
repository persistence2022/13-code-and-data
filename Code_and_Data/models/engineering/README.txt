Certified plane stress finite element assessment

The two finite element studies use the same preloaded flange model. The raw study transfers the hinge predictor with temporal interpolation. The contact study evaluates a single linear correction with a learned contact mask and state-local replacement on separate prescribed loading histories. Their geometric, constitutive, contact, load, observation and evaluation parameters are stored in models/raw/engineering_protocol.json and models/contact/engineering_protocol.json.

Requirements

MATLAB R2024b and Signal Processing Toolbox are the computation target. Python 3.12, NumPy and pypdf support the independent numerical checks and PDF export. Plotting uses the actual MATLAB graphics objects and exports editable FIG, vector EMF and vector PDF. Set RESEARCH_PYTHON to the full path of the desired Python interpreter before producing PDF figures. Commercial software is not included.

Execution

Add the directory containing run_engineering.m to the MATLAB path. Run the small module check with

run_engineering('pilot','contact',outputDirectory)

Run the complete calculations, reference histories, three policies, tolerance matrix, predictor comparisons and mesh comparisons with

run_engineering('compute','all',outputDirectory)

The output directory must be empty on the first use. Later invocations compare the source files and validate the content fingerprint of every cached computational result. A changed source requires a new output directory. Paths are resolved relative to the module and the outputDirectory argument.

Measure complete online and direct baseline costs with other production solvers paused

run_engineering('timing','contact',outputDirectory)

This call warms up the solver and runs three cyclic policy order repeats. Direct equilibrium plus counting and direct equilibrium plus a terminal certificate are reported separately. Operator assembly, dual factors, preloaded equilibrium, 27 calibration solves and hinge fitting are reported separately from online work. Cached setup measurements retain the environment of the original compute invocation. To obtain isolated setup measurements as well, start with a fresh output directory and invoke the timing mode before the compute mode.

Generate the four groups of figures after computation and timing

run_engineering('figures','contact',outputDirectory)

Independently verify assembly, a bilinear stress recovery patch, contact extraction geometry, 18 selected nonlinear equilibria, every terminal material demand interval and every recorded stopping condition using

python utilities/verify_engineering.py outputDirectory/contact

The same command with outputDirectory/raw checks the raw study. The verifier uses NumPy and independently implements contact equilibrium and rainflow counting. MATLAB computations and Python verification are separate execution records.

The Python function verify(dataDirectory, configPath) returns a result dictionary without changing the input files. dataDirectory may contain a results subdirectory or may be the results directory itself. configPath is optional when engineering_protocol.json is beside that results subdirectory. The command line accepts these two paths and an optional third path for a separate verification report.

Saved data can be placed under reference_data/raw/results and reference_data/contact/results. To recreate figures without altering the saved data, copy reference_data into a new output directory and invoke the figures mode for contact. The entry copies the required scientific configuration and MATLAB functions from models/contact into the output copy. The original reference_data directory remains unchanged. The setup_costs.json file contains the isolated operator and calibration measurements used in the cost figure. training_metrics.json describes the corresponding numerical calibration run.

Numerical interpretation

The 1000 N bolt quantity is an equivalent initial force parameter. The actual preloaded bolt force is solved and exported. The fixed stress observations consist of 31 positions at each of three interior depths and two bolt stresses. A history with N endpoints has N-1 queryable indices because its final endpoint duplicates its first. The two endpoint resolutions are nested evaluations of each deterministic load path. They do not constitute independent physical structures. Demand uses the retained residual half cycles, exponents 3 and 5 and a reference stress of 100 MPa.

Generated data

results/finite_element_operators.mat and its JSON counterpart contain the actual stiffness, contact extraction, load and stress matrices. history files contain the direct solutions and finite history demands. policy files contain the predictor, queried indices, stopping trajectory and certified terminal response. CSV files expose the comparison matrix, predictor comparison, mesh comparison, preload equilibrium, controller retention, stopping mechanism and cost components. The native figures are generated directly from these files.

# Certifying peak rainflow demand and site selection in unilateral contact

This repository contains the discrete mechanical models, load histories, stress fields, numerical algorithms and plotting inputs for the study. The examples distinguish uncertainty in peak rainflow demand from the loss incurred by selecting a particular observation site.

## Getting started

Use a writable working copy. The commands below start at the repository root. Use Python 3.12 in a fresh environment with assertions enabled.

```sh
git clone https://github.com/persistence2022/13-code-and-data.git
cd 13-code-and-data
python -m pip install -r requirements.txt
```

The core calculations use NumPy 2.3.5. Floating-point libraries can change the order of closely ranked queries. The plotting scripts use Matplotlib, PyMuPDF and locally installed Times New Roman fonts. See [software dependencies](Code_and_Data/Software_Dependencies.txt) for the mechanical solvers and [the data guide](Supplementary_Data_Guide.txt) for the physical quantities.

## Numerical experiments

```sh
python Certification/Rainflow/test_finite_rainflow.py
python Certification/Beam/two_beams.py
python Certification/Ring/branches.py
python Certification/Ring/replay.py
python Certification/Ring/online.py
python Certification/Ring/ordered.py
python Certification/Ring/site_choice.py
python Certification/Study/crosshead.py
python -B Certification/Study/selection.py
python -B Certification/Intervals/interval_boxes.py
python -B Certification/Intervals/extreme_checks.py
python -B Certification/Temporal/replay_temporal.py
python -B Certification/Temporal/adaptive_temporal.py --repeats 4
python -B Certification/Grillage/grillage.py
python -B Certification/Grillage/placement.py
python -B Certification/Grillage/modes.py
python -B Certification/Temporal/fixed_update.py
python -B Certification/Temporal/ring_controls.py --online --repeats 4
python -B Certification/Beam/long_records.py --repeats 4
python -B Certification/Grillage/placement_work.py --repeats 4
python -B Certification/Grillage/selective.py --repeats 4
python Strip/strip_comparison.py --repeats 1
python Certification/Continuum/prefix.py
```

* **Finite histories and beams.** The first script enumerates short histories, including ties and plateaus. The second solves the two-coordinate example and 16 coupled-beam histories. It replaces the five original CSV tables in [Beam](Certification/Beam). The [long-record calculation](Certification/Beam/README_long.md) uses the strongest rival in the loss bound for Table S31.
* **Rings.** The three fixed query sequences and adaptive policies use the same 72 histories. The branch calculation prints summary statistics. Replay and online acquisition write to `Certification/Ring/rerun`. The [ordered-range calculation](Certification/Ring/README_ordered.txt) writes three tables to `Certification/Ring/recomputed`. The scripts accept `--out` to redirect these outputs.
* **Strip.** A single sweep gives the operation counts for comparison with [the supplied tables](Strip/results). The default output is `Strip/recomputed`. Use ten repeats for the timing study. See [the strip model](Strip/README.txt) for units and condensation.
* **Three-dimensional example.** The last command recounts longitudinal stress histories at 45 exterior sites under four conditions. These observations illustrate the effect of stress recovery and contact assumptions. The discrete certificates address the specified discrete equilibrium.
* **Site selection.** [Ring decisions](Certification/Ring/README_selection.md) and [the crosshead study](Certification/Study/README.md) give the first acceptance for each rule in Table 6. The crosshead uses prescribed perturbations. Its case frequencies describe the chosen parameter grid. The selection calculation compares nominal histories and gives the nine additional ramp cases.
* **Interval extrema.** [The finite-box study](Certification/Intervals/README.md) compares projected minima, candidate signals and temporal bounds with direct extrema. [Endpoint and power comparisons](Certification/Intervals/README_extremes.md) reuse the 244,800 vertices to evaluate eight exponents, the three candidate histories at power five and the three-sample equality construction. See Sections 3.9, 3.10 and S20.
* **Query counts and timing.** [The temporal study](Certification/Temporal/README.md) separates fixed-order replay on 288 histories from adaptive acquisition on 72. The four-method timing study belongs to Section S21. Table 2 uses a separate experiment. The [five-method comparison](Certification/Temporal/README_controls.md) gives Tables 4 and S30. Add the midpoint replay to the fixed-order results for Table 7.
* **Sensor placement.** [The grillage study](Certification/Grillage/README.md) solves 12 loading histories at two resolutions and evaluates all 255 nonempty installations. Figure 15 uses the record-specific choices. The [force redistribution study](Certification/Grillage/README_modes.md) compares the minimum sensor count and uniqueness on four grids of 81 coefficients each. See Section 10.3, Figure 16 and Tables S29 and S32. The [selective calculation](Certification/Grillage/README_placement.md) tests whether reducing a single upper bound resolves the placement and gives Table S33.

Run timing experiments in separate processes on an otherwise idle machine. Plotting reads the supplied tables directly. To plot recomputed results, copy the corresponding tables into the locations in [Figure_map.csv](Figure_map.csv) in a working copy.

For Table 2 run `python Certification/Ring/matched_cost.py --repeats 4` in a fresh process. See [the timing protocol](Certification/Ring/README_cost.txt) for common preparation, calibration, fitting and online work. For the separate measurements with per-path fitting in Section S13.3 and for the strip, run `python Certification/Ring/benchmark.py` and `python Strip/strip_comparison.py --repeats 10` separately on an otherwise idle machine. Wall times depend on the hardware and numerical libraries.

## Mechanical calculations

[Code_and_Data](Code_and_Data/README.txt) separates prescribed inputs in `model_data`, solvers in `models` and reference fields in `reference_data`. The [additional studies](Extensions/README.txt) cover query budgets, changes in the controlling site, mesh refinement and cost. Secondary analyses in [Analysis_Code](Analysis_Code/README.txt) use the numerical tables in `Data` and `Results`.

Use MATLAB R2024b with Signal Processing Toolbox. Set `RESEARCH_PYTHON` to the Python executable and `RESEARCH_OUTPUT_ROOT` to a separate writable directory. From the repository root in MATLAB, run

```matlab
cd Code_and_Data
run_research('verify')
run_research('reproduce','decision')
cd ..
run_assessment('verify')
addpath('Publication_Figures')
reproduce_figures([], 'check')
```

The decision calculation recomputes the ring histories. See [the model instructions](Code_and_Data/README.txt) for the other studies. Regenerating the nonlinear two-plate solutions requires Abaqus/Standard 2025. Recounting the exported fields uses Python alone.

## Figures

```sh
python Certification/Plots/plots.py
python Vector/render.py
```

[Figure_map.csv](Figure_map.csv) relates the article numbers to model outputs and plotting sources. Figure, table and section labels in the model collection are local identifiers. Paths beginning with `Figures/` identify the companion article artwork outside this repository.

| Article figures | Source |
| --- | --- |
| 01 and 09 | Editable PowerPoint diagrams in the companion artwork |
| 02, 05, 10, 14, 16 and the graphical abstract | `Certification/Plots/plots.py` reads the ring, beam, temporal, interval and grillage tables and writes to `Certification/Plots/rendered` |
| 13 | Editable PowerPoint drawing and plot in `Figures/Figure_13.pptx` with [the plotted points](Certification/Study/ramp_plot.csv) and [thresholds](Certification/Study/crosshead_thresholds.csv) |
| 15 | Editable PowerPoint drawing and plot in `Figures/Figure_15.pptx` with [geometry](Certification/Grillage/model.json) and [placement outcomes](Certification/Grillage/placement.csv) |
| 03, 04, 06, 07, 08, 11, 12 | Local model labels 03, 20, 09, 12, 13, 14, 17, respectively |
| S1 to S12 | Matching supplementary labels |

[Vector/render.py](Vector/README.txt) typesets the last two groups in `Vector/rendered`. The [source map](Vector/Source_map.csv) gives the separate input keys. To plot newly computed ring results, replace `replay_by_path.csv` in `Certification/Ring` in a working copy. The [MATLAB plotting programs](Publication_Figures/README.txt) regenerate numerical source figures using the local model labels.

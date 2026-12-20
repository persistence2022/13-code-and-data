Peak demand and site selection

Numbers below are local identifiers for the computational collection.

Budgets contains the full query sequences and fixed-order comparisons.
The three orders share 72 histories across six structural operators.
All 33 budgets per sequence include the uncorrected history. The hybrid
interval intersects the global root interval with available local bounds.
The competitor bound excludes the selected site from its own rivals.
See Figure 19 and Table S20.

Exchange contains demand crossings and controlled transfer calculations
for O4_P10. The 176 transfers reuse 60 target histories. The 56 matched
pairs compare predictions on the same and opposite sides at equal
distance from the target. See Figure 20 and Section S10.

Mesh contains the independent strip solver and site demands. The
17 meshes share the stress observations. Single-element recovery and
averaging at nodes use the same displacement field. See Figure S11.

Scale contains three timed 65-endpoint histories on the 192 by 24
mesh. Scale/Summary.csv uses each original path as the unit. Times
vary across runs. Scale/Combined.csv adds a common mean calibration
once to an online total when a predictor is used. See Figure S12 and
Table S21. Rerunning the timings will change the elapsed-time panels.

The MATLAB entry point in the parent folder is run_assessment. Individual
commands and inputs are specified in the four folders. Raw model definitions
remain under Code_and_Data. All CSV files here are derived quantities.
For a standalone plot, run plot_assessment(outputDirectory) with this
directory on the MATLAB path. Times New Roman and Windows are used for
the supplied PDF and EMF files. The FIG files remain editable in MATLAB.

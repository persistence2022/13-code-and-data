Numerical plotting sources

The figure numbers here identify local model calculations. Use
../Figure_map.csv to match them to article numbers. Dependencies.json
lists the plotting programs and numerical inputs. The model arrays
are in ../Code_and_Data/reference_data.

In MATLAB R2024b with Signal Processing Toolbox, add this directory to
the path and run

  reproduce_figures([], 'check')
  reproduce_figures('path/to/new_output', 'all')

Use a fresh output directory. The numerical groups are certificate,
mechanism, parameter, decision, engineering, continuum and assessment.
Use the group name in place of 'all' to produce one group. The assessment
group uses ../Extensions/plot_assessment.m with CSV files under Budgets,
Exchange, Mesh and Scale. Windows is required for EMF export. Vector PDF
export requires pypdf in the environment selected by RESEARCH_PYTHON.

See ../README.md for the scripts that generate the article figures
and the graphical abstract.

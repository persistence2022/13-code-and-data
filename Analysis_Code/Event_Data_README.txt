Event partition data

export_event_evidence.m reads the 34 saved mechanism MAT results in Code_and_Data/reference_data/mechanism/results and exports the family, controlling-set and polynomial-root arrays to Data. The results folder and output folder can be passed explicitly. It uses MATLAB load and jsonencode and does not solve equilibrium equations.

From the package root in MATLAB:
addpath('Analysis_Code'); export_event_evidence();

Then run with Python 3:
python Analysis_Code/reduce_event_tables.py

An optional first Python argument selects another data directory. The reduction writes the family comparison, complete controlling intervals, strict exchanges, O4_P10 events and data dictionary as CSV. Numerical controlling sets use the stored relative demand tolerance and are distinguished from symbolic coefficient identities.

To generate new scientific event partitions, use run_research('reproduce','mechanism') in Code_and_Data. The resulting folder containing the 34 family MAT files can be passed as resultsRoot to export_event_evidence(resultsRoot,outputRoot).

Numerical figures

The first column of Source_map.csv gives the article number. The
data_collection_id column gives the local model identifier. Paths
beginning with Figures/ identify the companion article artwork outside
this repository. Paths beginning with Vector_inputs/ are relative to
this folder. Other input paths start at the repository root.
Each input PDF retains its source key. The output filename follows the
article number.

Vector_inputs contains the vector exports for the seven main and twelve
supplementary numerical figures in this group. To typeset the supplied
vector streams, run

    python render.py

Outputs appear in rendered/. The optional --fonts path must contain
the locally installed Times New Roman files times.ttf and timesbd.ttf.
The program was tested with Python and PyMuPDF 2.2. The script updates
text and styles without redrawing the data curves or markers. After any
change to the MATLAB geometry, review the placement of the text again.

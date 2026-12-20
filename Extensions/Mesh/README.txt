Spatial sampling and stress recovery in the plane-stress strip

Run python mesh_probe.py in this directory with Python 3.10 or later and
NumPy. The optional first argument gives an alternate output folder.
The script reads two files under Code_and_Data at the repository root.
The input definitions are in models/engineering/models/contact/
engineering_protocol.json. The reference solutions on the first three
meshes are in reference_data/engineering/contact/results/
mesh_material_demands.csv.

The independent plane-stress implementation assembles bilinear elements
with two Gauss points per direction, eliminates vertical blocks of nodes
along the strip, and solves the condensed compression-only contact
equations. Reconstructed displacements provide the uncondensed nodal
residuals. The three load histories in loads() use 65 endpoints, including
the repeated endpoint. Plate stresses at 93 physical coordinates and
axial stresses at two bolts are counted separately. A constant bolt
preload does not change stress ranges. Reference stress is 100 MPa.
Rainflow counting retains residual half cycles at the fixed start.

There are 17 meshes with nx equal to eight times ny. For ny equal to 16,
32 or 48 the observation coordinates lie on nodes. Four one-sided
recoveries and the arithmetic mean of the four stresses at each endpoint
are evaluated on the same displacements. The right_top rule uses the
element extending toward increasing x and y. Averaging precedes counting.
For ny equal to 8, 24 and 40 all plate observations are at cell centers.
All other non-nodal cases use the unique element containing the point.

Mesh_Summary.csv reports maximum fifth-power demand, governing index,
retention at the site chosen on the 32 by 4 mesh, and absolute peak
difference normalized by the indicated reference mesh peak. Ratios are
fractions. The final two columns give maximum equilibrium and foundation
law residuals in N. Fixed_Point_Demands.csv reports coordinates in mm,
dimensionless demands and stress ranges in MPa. Site indices follow the
three plate depths in increasing x, then the left and right bolts.
Comparison_to_Manuscript.csv compares the independent and original
solutions for the three common meshes. Site errors are maximized over all
95 locations and normalized by each quantity's reference peak.

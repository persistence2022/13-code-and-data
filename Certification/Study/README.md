# Two-site crosshead study

## Calculation

From the Data and Code directory, run

```
python Certification/Study/crosshead.py
```

Python 3.12.16 with the standard library was used. The program writes four CSV tables under `Certification/Study/recomputed`. The option `--out DIRECTORY` selects another output directory. All inputs are specified below and in `crosshead.py`. No random sampling or external files are required.

## Mechanical model

The end displacements of a rigid crosshead are positive upwards. Rods at x = −100 and +100 mm carry 100 N of initial tension each, balanced by pads compressed by 0.01 mm. Each rod and each compression-only pad has stiffness 10,000 N/mm. A central torsional spring of stiffness 10⁸ N mm/rad permits free vertical translation. Its small rotation is (u₂ − u₁)/200 with displacements in mm. Thus, at end i with opposite end j, equilibrium in N is

```
100 + 10000 u_i + 2500 (u_i − u_j) + 10000 min(u_i − 0.01, 0) = F (1 ± e/100).
```

The minus sign applies at the left end. The total force is 2F, applied at eccentricity e in mm. The two observed stresses are (100 + 10000 uᵢ)/Aᵢ in MPa. The right rod area is 100 mm². Left areas of 100, 99.9 and 99.5 mm² are paired with rod lengths EAᵢ/10000 in mm for E = 200,000 MPa, keeping the axial stiffness fixed. Each eccentricity from −2 to +2 mm in steps of 0.1 mm is held constant over one record. Each history is evaluated at both powers m = 3 and 5 using 100 MPa as the reference stress.

| History | Ordered values of F (N) |
|---|---|
| Ramp | 0, 100, 200, 350, 500, 650, 800, 950, 1100 |
| Pulse | 0, 200, 500, 800, 1100, 850, 600, 350, 100 |
| TwoPeaks | 0, 200, 500, 750, 300, 600, 1100, 450, 100 |
| Return | 0, 200, 500, 800, 1100, 850, 600, 350, 0 |

The initial translation is F/20000 mm through F = 200 N and (F − 100)/10000 mm above it. Under this constraint the structural dual norm of the residual is |Fe/100|√(2/15000). At each step a full equilibrium replaces the uncorrected load with the largest positive norm. The first occurrence resolves a tie. All occurrences of that load share the correction. Solved states have zero analytical residual. The stress radius at each site is the residual norm times (10000/Aᵢ)/√12000 plus 10⁻⁸ MPa. The global root enclosure uses all nine samples. When every adjacent sign and every range comparison is strict across the stress intervals, the pairwise range enclosure is intersected with the global enclosure. Rainflow counting includes half cycles at both ends of each finite history.

A query counts one additional equilibrium for a distinct load within a case. Query totals sum the first stopping budgets for separately evaluated cases. They exclude the initial translation, residual calculations, later budgets and reference solutions. The reference enumerates all four contact sets for each sample after the stopping decisions have been made.

## Decisions and tables

Site 1 is the left rod and site 2 is the right rod. The nominal selection maximizes the estimated demand, with ties resolved by the smaller site index. Let L and U denote the largest site lower and upper limits. All rules require 2(U − L)/(U + L) ≤ 0.10. The additional loss threshold is 0.05.

| Rule | Additional requirement |
|---|---|
| width | None |
| inclusive | 1 − Lᵢ/U ≤ 0.05 for the nominal site i |
| rival | max(0, 1 − Lᵢ/Uⱼ) ≤ 0.05 for the nominal site i and its rival j |
| optional | Keep the nominal site if it passes the rival test. Otherwise minimize the rival bound over the two sites, prefer the smaller index in a tie and require the minimum to pass. |

The rival bound is zero if the rival upper limit is zero. All widths, bounds and losses are fractions. Each case is identified by history, eccentricity, left area and exponent. The 984 combinations carry equal weight in the descriptive totals.

- `crosshead_budgets.csv` gives the common sequence, including budget zero. The last force is the load just corrected. The d, l and u columns give the estimated demand, lower limit and upper limit. A local flag of one denotes a strict trace. The optional site and bound are recorded even at budgets that fail acceptance.
- `crosshead_cases.csv` gives the reference demands, governing site, order of queried forces, number of distinct forces and first accepted result for each rule. Extra queries and site changes are measured from the first width stop. For that stop the reported bound is the rival bound, recorded for comparison only. The loss is one minus the selected reference demand divided by the larger reference demand. Slack is the bound minus the loss. The optional reassignment flag compares the accepted site with the nominal choice at the same budget. A width violation indicates a loss above 0.05 at the width stop.
- `crosshead_summary.csv` aggregates query counts, additional queries, delays, delays for choices whose reference loss already met the threshold, violations, worst losses and changes of site. A delay means that a rule needed more queries than width alone. The value `all` aggregates the indicated factor.
- `crosshead_thresholds.csv` gives the open lower and closed upper limits of positive eccentricity for a zero-query Ramp width pass with loss above 0.05. Reversed limits mean the interval is empty. Counts refer to the prescribed grid.

## Figure 13

The rod and pad at each end share a vertical displacement. The drawing is schematic. The file ramp_plot.csv contains percentages at the 13 eccentricities from 0 to 1.2 mm for the ramp, exponent 5 and left area 99.9 mm². Take 100 times width at budget zero from crosshead_budgets.csv. The loss ordinate is 100 × (1 − reference_left / max(reference_left, reference_right)) from crosshead_cases.csv. The shaded interval uses the matching row of crosshead_thresholds.csv. Lines join the sampled points.

## Choice of the nominal history

Run `python -B Certification/Study/selection.py` from the data root. The command reads crosshead_cases.csv and writes controls.csv and shifted_ramp.csv to the same default output folder. In each controls row the three parts of the name specify the stress centres used for bounds (original, shift, both or fullstep), the propagation rule (uniform with local refinement, weighted or ordered with all previous refinements), and the centre used for the choice (orig, shift or full). The step applies the inverse structural stiffness to the residual, then recomputes the residual. The width, rival and inclusive rows record the first passing budgets. Initial uses the uncorrected load history. For nonzero eccentricity justmax corrects the highest load and minimum1 requires at least one correction before testing width. Queries count additional equilibrium solutions. Initial_accept counts zero-query stops. Over5 counts actual losses above 5%, wrong counts losses over 1e-9. Widthfail and rivalfail count violations of the corresponding limits at that stop. Widths and losses are fractions.

The nine separate ramp cases use exponent five. The lower and upper areas delimit the open interval in which the shifted nominal demand chooses the left rod and its true loss exceeds 5%. Width is checked separately. Rods 1 and 2 denote the left and right rods. All forces and other geometric parameters are unchanged.

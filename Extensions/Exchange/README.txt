Governing-site exchange in O4_P10

In MATLAB with Signal Processing Toolbox, change to this folder and call

    exchange_test

An optional argument selects the output directory. For example, exchange_test(fullfile(pwd,'Derived')) writes the four tables listed below. The function restores the original search path on exit. A separate workspace and network access are unnecessary.

The preloaded eight-coordinate model, loading direction and stress scale come from Code_and_Data/model_data/mechanism/operators.json, Code_and_Data/model_data/mechanism/cases.json and Code_and_Data/model_data/decision/algorithm.json. The finite-block convention counts full stress ranges and retains residual half cycles. All material points are included. The two exchange amplitudes and local demand polynomials are read from Code_and_Data/reference_data/mechanism/cases/O4_P10.json. Reproduction requires the functions in Code_and_Data/models/decision and its dependencies folder.

Design

For each exponent m in {3,5}, let a* denote the exchange of sites 129 and 177. At target amplitude a = a* + s d, the sign s is either -1 or 1. The positive offsets d are 1, 2 and 5 times 10^k for k from -7 to -4, followed by 0.001, 0.002 and 0.004. The entire displacement history at a neighbouring amplitude b serves as the prediction for the target loading. The same operator, geometry, initial stress and load shape are used for both. Each transfer is an uncorrected prediction. The reference solution evaluates the target equilibrium directly.

The opposite and same cases use b = a* - 2s d and b = a* + 2s d, respectively. These transfers give 60 predictions each on the same 60 targets. For d at most 0.002 the matched_same cases use b = a* + 4s d. Their absolute amplitude change 3d matches the opposite case at the same target. The 56 matched comparisons therefore involve two predictions of each of 56 targets within the original 60. These deterministic contrasts reuse a single load shape.

Output

Exchange_cases.csv contains one row per transfer. The exponent, offset, side and transfer identify each row. Site indices start at one. The margin is one minus the second-largest target demand divided by the maximum. The peak relative error is the absolute difference of predicted and direct maxima divided by the direct maximum. The width is twice the difference of the upper and lower peak bounds divided by their sum. The loss and competitor_loss columns contain the selection-loss bounds using the largest upper bound over all sites and over other sites, respectively. The actual loss uses the target demand at the predicted site. The amplitude and selection components sum to the original bound. The linear loss uses the local slope times d for opposite transfers and zero on the same side. The absolute remainder is the absolute difference between actual and linear losses. All demands, losses, widths, margins, amplitude coordinates and relative errors are dimensionless. A fraction of 0.01 represents one percent. Stress is measured in MPa and force in N. The maximum force residual is the largest endpoint Euclidean norm of the equilibrium residual for the transferred prediction. The equilibrium residual is the larger of the maximum endpoint residuals of the two direct solves. The count difference is the maximum absolute discrepancy between native and short-history counting across the target sites, divided by the target peak.

Exchange_summary.csv groups the rows by exponent, transfer and loss tolerance. Each transfer is assessed twice at width 0.10, once with loss tolerance 0.05 and once with diagnostic tolerance 0.0001. The latter is one basis point. The same predictions enter both assessments. Strict reductions of the bound are counted when they exceed 1e-12 in absolute value.

Exchange_slopes.csv gives the common demand at the exchange, the relative gap to the next distinct site and the amplitude derivative of the demand difference between sites 129 and 177. The polynomial coefficients use a centred local coordinate spanning -1 to 1 on the corresponding cell. The loss slope equals the absolute amplitude derivative divided by the common demand. A centred difference of direct equilibrium and rainflow calculations uses an amplitude step of 1e-6.

Exchange_matched.csv compares equidistant donors at fixed target amplitude. The two final columns give the maximum norm of the sum of the residual vectors and the maximum absolute sum of the signed stress errors across corresponding endpoints and material points.


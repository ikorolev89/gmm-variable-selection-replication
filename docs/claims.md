# Numerical checks for the paper and online appendix

Each comparison uses the unrounded estimates. Unless indicated otherwise, the first number is for Design 1 and the second for Design 2. Percentage changes in RMSE equal 100 times the ratio of the two RMSEs minus 100. Positive changes indicate higher error for the first estimator. Intervals are pointwise paired 95% Monte Carlo intervals.

Targets include the printed values and supporting calculations for qualitative comparisons. See the separate grid results for Appendix B.2.

## Abstract, introduction, and conclusion

| Comparison | Computed | Target | Check |
|:---|:---|:---|:---|
| Combinations of design, sample size, and signal strength | 16 | 16 | Pass |
| Designs where penalized bridge beats BIC in exact selection but loses in RMSE at n = 100, c = 1 | 2 | 2 | Pass |
| Settings where a feasible estimate beats the oracle | 0 | 0 | Pass |
| Settings where refitted bridge matches oracle RMSE | 5 | 5 | Pass |
| Of these, settings where bridge always selects the true model and BIC is within two percentage points in selection and 0.5% in RMSE | 5 | 5 | Pass |

## Sections 2–4 and Appendix C.1

| Comparison | Computed | Target | Check |
|:---|:---|:---|:---|
| Main estimates based on 10,000 draws | 160 | 160 | Pass |
| Estimates affected by the bound | 0 | 0 | Pass |
| RMSE entries with three and four suggested decimal places (Astier and Wolak) | 38, 122 | 38, 122 | Pass |
| Design and sample size combinations with constant oracle RMSE across c | 4 | 4 | Pass |
| Design and sample size combinations with constant full RMSE across c | 4 | 4 | Pass |
| Lowest feasible RMSE, Design 1, n = 100, c = 1/4, 1/2, 1, 2 | Lasso, Unrestricted, Refitted elastic net, BIC | Lasso, Unrestricted, Refitted elastic net, BIC | Pass |
| Lowest feasible RMSE, Design 2, n = 100, c = 1/4, 1/2, 1, 2 | Unrestricted, Unrestricted, Refitted elastic net, Refitted bridge | Unrestricted, Unrestricted, Refitted elastic net, Refitted bridge | Pass |
| Lowest feasible RMSE, Design 1, n = 1,000, c = 1/4, 1/2, 1, 2 | AIC, Refitted bridge, Refitted bridge, Refitted bridge | AIC, Refitted bridge, Refitted bridge, Refitted bridge | Pass |
| Lowest feasible RMSE, Design 2, n = 1,000, c = 1/4, 1/2, 1, 2 | AIC, Refitted elastic net, Refitted bridge, Refitted bridge | AIC, Refitted elastic net, Refitted bridge, Refitted bridge | Pass |

## Section 4.1, n = 100

| Comparison | Computed | Target | Check |
|:---|:---|:---|:---|
| Design 1, c increases from 1/4 to 1/2, methods with higher exact selection and fewer omissions | 5 | 5 | Pass |
| Design 1, c increases from 1/4 to 1/2, estimators with higher RMSE out of eight | 8 | 8 | Pass |
| Design 2, c increases from 1/4 to 1/2, methods with higher exact selection and fewer omissions | 5 | 5 | Pass |
| Design 2, c increases from 1/4 to 1/2, estimators with higher RMSE out of eight | 7 | 7 | Pass |
| Design 2, c increases from 1/4 to 1/2, exception | Refitted Lasso | Refitted Lasso | Pass |
| Design 1, bridge exact selection at c = 1/4 and 1/2 (%) | 2.1, 39.8 | 2.1, 39.8 | Pass |
| Design 1, penalized bridge RMSE increase from c = 1/4 to 1/2 (%) | 25.6 | 25.6 | Pass |
| Design 1, bridge omission cost at c = 1/4 and 1/2 (Appendix C.2) | 0.0176, 0.0289 | 0.0176, 0.0289 | Pass |
| Settings where unrestricted GMM ranks first at c = 1/4 or 1/2 | 3 | 3 | Pass |
| Design 1, c = 1/4, Lasso exact and empty models (%) | 10.3, 40.2 | 10.3, 40.2 | Pass |
| Designs with refitted elastic net below AIC and penalized elastic net above AIC, c = 1 | 2 | 2 | Pass |
| Elastic net extra regressors, c = 1 (%) | 10.33, 14.96 | 10.33, 14.96 | Pass |
| Elastic net omissions, c = 1 (%) | 1.91, 6.08 | 1.91, 6.08 | Pass |
| AIC extra regressors, c = 1 (%) | 27.12, 27.20 | 27.12, 27.20 | Pass |
| AIC omissions, c = 1 (%) | 2.31, 5.70 | 2.31, 5.70 | Pass |

## Section 4.2, n = 1,000

| Comparison | Computed | Target | Check |
|:---|:---|:---|:---|
| Designs where only AIC improves on unrestricted GMM at c = 1/4 | 2 | 2 | Pass |
| Settings at c ≥ 1/2 where seven of eight estimators improve on unrestricted GMM and penalized Lasso is the exception | 6 | 6 | Pass |
| Settings at c ≥ 1/2 where BIC is within 0.5% of the lowest feasible RMSE | 6 | 6 | Pass |
| Bridge omissions, c = 1/4 (%) | 29.9, 60.9 | 29.9, 60.9 | Pass |
| AIC omissions, c = 1/4 (%) | 1.8, 9.3 | 1.8, 9.3 | Pass |
| Bridge cutoff and Design 2 coefficient on regressor 5 at c = 1/4 | 0.111, 0.125 | 0.111, 0.125 | Pass |
| Designs where all five methods retain every relevant regressor at c = 1 | 2 | 2 | Pass |
| Designs where only bridge always excludes both irrelevant regressors and refitted bridge matches oracle RMSE at c = 1 | 2 | 2 | Pass |
| AIC extra regressors, c = 1 (%) | 24.53, 25.39 | 24.53, 25.39 | Pass |
| BIC extra regressors, c = 1 (%) | 1.59, 1.45 | 1.59, 1.45 | Pass |
| Designs where all five methods retain every relevant regressor at c = 2 | 2 | 2 | Pass |
| Designs where only bridge always excludes both irrelevant regressors and refitted bridge matches oracle RMSE at c = 2 | 2 | 2 | Pass |
| AIC extra regressors, c = 2 (%) | 24.53, 25.39 | 24.53, 25.39 | Pass |
| BIC extra regressors, c = 2 (%) | 1.59, 1.45 | 1.59, 1.45 | Pass |

## Sections 4.1, 4.3, and Appendix C.2

| Comparison | Computed | Target | Check |
|:---|:---|:---|:---|
| Settings where refitting lowers RMSE for Lasso | 13 | 13 | Pass |
| Settings where refitting lowers RMSE for Bridge | 13 | 13 | Pass |
| Settings where refitting lowers RMSE for Elastic net | 15 | 15 | Pass |
| Exceptions to lower RMSE after refitting outside n = 100 and c ≤ 1/2 | 0 | 0 | Pass |
| Refits preserving selection rates and omission cost across 16 settings and three penalties | 48 | 48 | Pass |
| Main estimates where omitted, retained, and irrelevant contributions sum to MSE | 160 | 160 | Pass |
| Design 1, n = 100, c = 1/4, Lasso relative to unrestricted before and after refitting (%) | -5.2, 3.8 | -5.2, 3.8 | Pass |
| Design 2, n = 100, c = 1/4, penalized Lasso has higher RMSE than unrestricted GMM | True | True | Pass |
| Lasso contribution to MSE from omitted regressors, n = 100, c = 1/4 | 0.0148, 0.0152 | 0.0148, 0.0152 | Pass |
| Lasso contribution to MSE from retained regressors, n = 100, c = 1/4 | 0.0028, 0.0064 | 0.0028, 0.0064 | Pass |
| Lasso contribution to MSE from irrelevant regressors, n = 100, c = 1/4 | 0.0004, 0.0006 | 0.0004, 0.0006 | Pass |
| Lasso at n = 100 and c = 1/4, retained contribution more than doubles and accounts for most of the MSE increase | True | True | Pass |

## Section 4 and Appendix C.3

| Comparison | Computed | Target | Check |
|:---|:---|:---|:---|
| Where the interval for the two lowest RMSEs covers a zero gap | Design 1, n = 100, c = 2 | Design 1, n = 100, c = 2 | Pass |
| Two lowest feasible RMSEs at the near tie in Design 1, n = 100, c = 2 | BIC, Refitted bridge | BIC, Refitted bridge | Pass |
| Largest variance share (%), Design 1 with n = 100 and c = 2, then both designs with n = 1,000 and c = 1 | 49.3, 34.2, 36.3 | 49.3, 34.2, 36.3 | Pass |

## Introduction and Appendix B.1

| Comparison | Computed | Target | Check |
|:---|:---|:---|:---|
| Permitted increases in Q for dropping one regressor at n = 100, relative (%) then absolute | 4.71, 4.61 | 4.71, 4.61 | Pass |
| Highest exact selection rate under Caner and Zhang (%) | 3.7 | 3.7 | Pass |
| Settings at n = 1,000 with exact selection below 3% under Caner and Zhang | 8 | 8 | Pass |
| Settings with higher exact selection under Caner, Han, and Lee | 16 | 16 | Pass |
| Elastic net settings with lower RMSE under Caner, Han, and Lee | 10 | 10 | Pass |
| Elastic net settings where Caner and Zhang yield lower RMSE at c = 1/4 or at n = 100 and c = 1/2 | 6 | 6 | Pass |
| Refitted elastic net settings with lower RMSE under Caner, Han, and Lee | 10 | 10 | Pass |
| Refitted elastic net settings where Caner and Zhang yield lower RMSE at c = 1/4 or at n = 100 and c = 1/2 | 6 | 6 | Pass |
| Design 1, n = 100, c = 1/2, original unrestricted rate, original and revised omission rates (%) | 79.6, 1.7, 42.6 | 79.6, 1.7, 42.6 | Pass |
| Original refit relative to unrestricted, n = 100, c = 1/2 (%) | -0.0350, -0.0289 | -0.0350, -0.0289 | Pass |
| Designs where the paired interval for this gap includes zero | 2 | 2 | Pass |

## Section 4.3 and Appendix D, n = 100 and c = 1

| Comparison | Computed | Target | Check |
|:---|:---|:---|:---|
| Designs in which the RMSE ratio of refitted elastic net to refitted bridge increases at each overlap level | 2 | 2 | Pass |
| Lowest feasible RMSE at overlap 0.00 | Refitted elastic net, Refitted elastic net | Refitted elastic net, Refitted elastic net | Pass |
| Lowest feasible RMSE at overlap 0.50 | Refitted elastic net, Refitted elastic net | Refitted elastic net, Refitted elastic net | Pass |
| Lowest feasible RMSE at overlap 0.80 | Refitted elastic net, Refitted elastic net | Refitted elastic net, Refitted elastic net | Pass |
| Lowest feasible RMSE at overlap 0.95 | Refitted elastic net, Refitted bridge | Refitted elastic net, Refitted bridge | Pass |
| Refitted elastic net relative to refitted bridge at overlap 0.95 (%) | -2.6, 3.0 | -2.6, 3.0 | Pass |
| Design 1, interval endpoints for the RMSE ratio at overlap 0.95 | 0.959, 0.990 | 0.959, 0.990 | Pass |
| Design 2, interval endpoints for the RMSE ratio at overlap 0.95 | 1.009, 1.050 | 1.009, 1.050 | Pass |

## Appendix D, refitted elastic net minus refitted bridge at overlap 0.95

| Comparison | Computed | Target | Check |
|:---|:---|:---|:---|
| Overlap rows satisfying O + H + F = squared RMSE across all four levels | 80 | 80 | Pass |
| Omission rate difference (percentage points) | -4.88, -12.73 | -4.88, -12.73 | Pass |
| Irrelevant inclusion rate difference (percentage points) | 11.73, 24.29 | 11.73, 24.29 | Pass |
| Difference in omission cost (O) | -0.010573, -0.009470 | -0.010573, -0.009470 | Pass |
| Difference in estimation error on selected regressors (H + F) | 0.008608, 0.011469 | 0.008608, 0.011469 | Pass |
| Difference in total MSE (O + H + F) | -0.001965, 0.001999 | -0.001965, 0.001999 | Pass |

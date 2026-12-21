# Appendix B.2. Changing the adaptive elastic net grid

Differences compare refitted elastic net with AIC. Negative gaps favor the refit.

| Design | Grid | Triples | Omission (%) | RMSE | Gap (%) | 95% interval |
|:--|:--|--:|--:|--:|--:|--:|
| 1 | Tied | 3 | 1.9 | 0.1275 | -4.57 | [-5.37, -3.76] |
| 1 | Tied | 8 | 1.9 | 0.1278 | -4.35 | [-5.15, -3.53] |
| 1 | Tied | 13 | 1.9 | 0.1279 | -4.27 | [-5.08, -3.45] |
| 1 | Independent | 27 | 2.4 | 0.1279 | -4.32 | [-5.18, -3.46] |
| 1 | Independent | 512 | 2.4 | 0.1281 | -4.10 | [-4.96, -3.24] |
| 1 | Independent | 2,197 | 5.3 | 0.1410 | 5.54 | [4.24, 6.85] |
| 2 | Tied | 3 | 6.1 | 0.1322 | -1.59 | [-2.20, -0.98] |
| 2 | Tied | 8 | 5.8 | 0.1322 | -1.63 | [-2.22, -1.03] |
| 2 | Tied | 13 | 5.8 | 0.1322 | -1.63 | [-2.22, -1.03] |
| 2 | Independent | 27 | 9.0 | 0.1352 | 0.58 | [-0.12, 1.30] |
| 2 | Independent | 512 | 8.9 | 0.1352 | 0.65 | [-0.05, 1.36] |
| 2 | Independent | 2,197 | 13.3 | 0.1442 | 7.31 | [6.35, 8.29] |

## Endpoint checks

Counts compare 512 and 2,197 combinations on the same 10,000 draws per design.

| Design | New omissions | Avoided omissions | MSE change | From new omissions |
|:--|--:|--:|--:|--:|
| 1 | 296 | 1 | 0.0034676 | 0.0034756 |
| 2 | 439 | 2 | 0.0025012 | 0.0024980 |

In both designs, lowering the minimum alone changes no selected model. Allowing 100 at the two Lasso stages reproduces the largest grid's selections even when the ridge penalty is at most 10.

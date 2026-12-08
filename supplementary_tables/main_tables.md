# Main tables as displayed in the paper

The indexed CSV files retain full precision. The following tables use the manuscript display precision.

## Table 1. Dataset and analysis characteristics

| ID | GSM | Tissue / condition | Panel genes | Segmented cells | Matched molecules |
| --- | --- | --- | --- | --- | --- |
| M1 | GSM8595803 | Sham | 475 | 14,191 | 1,303,626 |
| M2 | GSM8595804 | D7 | 475 | 27,737 | 1,940,770 |
| M3 | GSM8595805 | D28 | 475 | 35,946 | 4,603,700 |
| M4 | GSM9460459 | Sham | 475 | 40,754 | 10,936,655 |
| M5 | GSM9460460 | D7 | 475 | 47,536 | 12,591,320 |
| M6 | GSM9460461 | D28 | 475 | 38,903 | 11,097,227 |
| M7 | GSM9460462 | D7 | 475 | 46,213 | 14,501,072 |
| M8 | GSM9460463 | D28 | 475 | 61,437 | 16,861,152 |
| H1 | GSM9526112 | Control · RV | 477 | 30,913 | 2,264,270 |
| H2 | GSM9526123 | Control · LV | 477 | 26,610 | 2,024,393 |
| H3 | GSM9526127 | Sarcoidosis · septum | 477 | 104,611 | 4,057,067 |

## Table 2. Whole-matrix projection accuracy

| Section | Area rel. L1 | Centroid rel. L1 | Area rel. L2 | Centroid rel. L2 | Area wins L1 | Area wins SSE |
| --- | --- | --- | --- | --- | --- | --- |
| M1 | 0.0867 | 0.1386 | 0.0544 | 0.1513 | 4/4 | 4/4 |
| M2 | 0.1021 | 0.1456 | 0.0657 | 0.1542 | 4/4 | 4/4 |
| M3 | 0.0720 | 0.1241 | 0.0461 | 0.1318 | 4/4 | 4/4 |
| M4 | 0.0546 | 0.1260 | 0.0381 | 0.1502 | 4/4 | 4/4 |
| M5 | 0.0564 | 0.1270 | 0.0397 | 0.1498 | 4/4 | 4/4 |
| M6 | 0.0622 | 0.1483 | 0.0436 | 0.1770 | 4/4 | 4/4 |
| M7 | 0.0617 | 0.1332 | 0.0442 | 0.1578 | 4/4 | 4/4 |
| M8 | 0.0617 | 0.1321 | 0.0448 | 0.1517 | 4/4 | 4/4 |
| H1 | 0.1319 | 0.1262 | 0.1114 | 0.1713 | 0/4 | 4/4 |
| H2 | 0.1318 | 0.1343 | 0.1007 | 0.1658 | 4/4 | 4/4 |
| H3 | 0.1366 | 0.1425 | 0.0984 | 0.1762 | 4/4 | 4/4 |

## Table 3. Alternative cardiomyocyte composition estimands and NNLS performance

| Column scaling | Reference | MAE (pp) | RMSE (pp) | Bias (pp) | Spearman ρ |
| --- | --- | --- | --- | --- | --- |
| Mean cell | A · centroids | 18.66 | 23.85 | 12.47 | 0.636 |
| Mean cell | B · equivalents | 18.38 | 23.31 | 12.41 | 0.656 |
| Mean cell | C · area | 17.83 | 23.18 | 1.54 | 0.557 |
| Mean cell | D · molecules | 16.58 | 21.66 | 3.64 | 0.615 |
| Unit library | A · centroids | 23.80 | 28.95 | 19.74 | 0.636 |
| Unit library | B · equivalents | 23.65 | 28.48 | 19.68 | 0.656 |
| Unit library | C · area | 19.55 | 25.01 | 8.80 | 0.557 |
| Unit library | D · molecules | 19.07 | 24.31 | 10.90 | 0.615 |

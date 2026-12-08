# Reproducing the published outputs

Start at the repository root. Verify `SHA256SUMS.txt` before generating outputs. The portable command is `python -B scripts/reproduce.py --config config.example.yaml STAGE`. Replace `STAGE` with an entry in the guide below. `mouse-all` and `human-all` run their required stages in order. The two study workflows keep measurements and counters separate.

| Stage or program | Scientific operation and principal result |
| --- | --- |
| `scripts/geo_inputs.py`, `mouse-inputs`, `human-inputs` | List or obtain the named GEO records, verify downloaded SHA-256 and stage the required input formats |
| `mouse-preprocess` | Audit cell–gene counts and panel annotation, repair cell polygons and build the tissue support and circular virtual grids |
| `mouse-projection` | Use transcript coordinates to obtain the direct count, assign each cell by its centroid or project its counts by fractional overlap. Compute comparable matrix and gene losses |
| `mouse-risk`, `mouse-monte-carlo` | Condition on each cell–gene count. Compare simulated and analytic squared risks, include the unsampled category, and resolve the method difference and cross-term |
| `mouse-mapping`, `mouse-depth` | Retain geometry support definitions and sample compact cell–gene counts for the depth-matching sensitivity |
| `mouse-median`, `human-median` | Compute the conditional median for absolute loss and compare it with the conditional mean and rounding |
| `human-projection` | Reconstruct the panel matrix and project each human section under the same definitions and formal offsets |
| `mouse-nnls` | Fit held-out nonnegative least squares references and compare four composition targets with two reference-column normalizations |
| `figures` | Produce the formal plates and individual panels from the 52 frozen sources |
| `scripts/build_tables.py` and `scripts/build_display_views.py` | Reconstruct the 22 final CSV tables and verify the nine display conversions in a separate output directory |

[Module provenance](../data_manifest/numerical_code_provenance.csv) describes how the accepted numerical modules were made portable. The wrappers pass relative input and output locations. Use `scripts/reproduce.py` to stage model inputs before invoking any historical module directly. The numerical stages write into `outputs/numerical/` by default. Within each stage, `04_processed/` contains derived intermediates and `05_results/` contains result tables. Scripts and lookup files installed by `init` are reproducible working copies.

## Units and definitions

A GSM or section is the descriptive unit. Grid offsets, spots, genes and cells are repeated technical units at the levels stated in the relevant table. The conditional geometry model fixes cell–gene counts and allocates molecules according to the observed overlap areas. The unsampled category retains the uncaptured probability. Alignment η is a residual risk quantity. It does not identify a subcellular localization mechanism.

For observed counts Y and prediction P on the specified support, L1 is Σ|P−Y| and SSE is Σ(P−Y)². Relative L1 divides L1 by ΣY. Relative SSE divides SSE by ΣY². Relative L2 is √SSE / √ΣY² on the **same** support. Compute a mean of Relative L2 from the individual ratios. RMSE is √(SSE/n), using the reported denominator. Displayed averages retain the paper's per-gene, per-grid and per-section rules. For a nonzero call the threshold is strictly greater than zero. Leave undefined precision undefined for a predictor with no positive calls. The [symbol dictionary](../data_manifest/symbol_dictionary.csv) and [table index](../data_manifest/table_index.csv) provide panel- and table-specific details.

For composition, cell counts, area-weighted cell equivalents, physical overlap area and measured panel-transcript contributions are distinct targets. Rescaling the NNLS reference columns can preserve fitted expression while changing the fractional coefficients. The study's human series is an independent same-platform dataset. Submission groups and grid offsets do not establish experimental batches or additional biological replicates.

## Offline evidence

After preparing the four locally assembled files as described in the [README](../README.md), the artwork replay copies six renderer modules and the 52 panel sources into a temporary directory before rendering. The table replay reconstructs the final files from their listed inputs. The numerical test uses a real single-gene mouse excerpt and small synthetic checks of the algebra, geometry, allocation and human file adapter. No raw GEO acquisition is necessary for these paths. The test environment and scope are described in the [README](../README.md).

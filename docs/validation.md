# Validation

## What was compared

The reference is the authors' published vector assignment (`sgID_AB`) for each cell in GEM groups 1–12 of the [Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013) K562 day-6 essential-scale screen. The unit of comparison is a GEM group and a barcode. All 76,185 reference cells occur in the 148,229 filtered GEX rows. These groups come from one experiment.

A match requires a pipeline `single` call with the same vector. Overall concordance divides matches by common barcodes. Conditional concordance divides matches by common barcodes called `single`. The reference table contains selected cells. Neither rate measures precision on the entire exported population.

## Assignment results

All rows use a minimum ratio of 3. Counts and denominators are available [by lane](benchmarks/concordance.tsv).

| Calculation                                | GEM groups | min_umi |    Single | Shared single |       Same vector / common | Same vector / shared single | Single outside reference |
| ------------------------------------------ | ---------- | ------: | --------: | ------------: | -------------------------: | --------------------------: | -----------------------: |
| Archived run                               | 1–12       |       5 |   104,551 |        73,515 |   72,985 / 76,185 (95.80%) |                      99.28% |                   31,036 |
| Archived scores, threshold reapplied       | 1–12       |      10 |   100,711 |        71,404 |   70,896 / 76,185 (93.06%) |                      99.29% |                   29,307 |
| Archived run                               | 4          |       5 |     5,082 |         3,557 |     3,532 / 3,681 (95.95%) |                      99.30% |                    1,525 |
| Archived scores, threshold reapplied       | 4          |      10 |     4,941 |         3,480 |     3,455 / 3,681 (93.86%) |                      99.28% |                    1,461 |
| Corrected assignment                       | 4          |       5 |     5,128 |         3,570 |     3,544 / 3,681 (96.28%) |                      99.27% |                    1,558 |
| **Corrected assignment, current defaults** | **4**      |  **10** | **4,985** |     **3,492** | **3,466 / 3,681 (94.16%)** |                  **99.26%** |                **1,493** |

The archive used version 0.1.0dev. The threshold replay uses the two integer scores in each archived assignment row. It retains the original treatment of shared features. The corrected comparison reruns assignment on the archived lane 4 feature matrix and filtered GEX barcodes using 1.1.0dev. The other 11 feature matrices were unavailable locally. The archived scores cannot recover their corrected assignments.

### Effect of shared features on lane 4

16 of 4,565 distinct features map to multiple vectors. Across 7,132 filtered cells, 1,171 had at least one such count. The original vector sum was 4,816,886. The feature matrix contains 4,766,299 counts, including 42,696 ambiguous counts. The excess of 50,587 reflects features credited to two or three vectors.

At the default thresholds, 44 former `multi` cells became `single`, 27 became `unassigned` and one zero-count cell moved from `unassigned` to `no_guide_reads`. No retained single changed vector. The 44 new singles include 12 reference cells, 11 of which matched. The remaining 32 have no published comparison. Removing shared evidence can change a close decision in either direction. See [assignment rules](methodology.md).

### Sensitivity of the historical ALIVE input

The [population summary](benchmarks/population_summary.tsv) uses the archived pooled H5AD. Every exported barcode and vector was checked against the corresponding archived assignment table. The 31,036 entries outside the reference account for **29.69%** of that file. Their median GEX depth was 12,516.5 UMIs, compared with 12,402 for the 73,515 common singles. Similar depth cannot establish the correctness of a label or isolate the effect of cell quality.

At the historical ALIVE minimum of 64 cells per target, 206 non-control labels reached that count in the common subset and 455 in the whole file. Including the additional cells changed the candidate set by 249 targets before sequence availability checks. The archived ALIVE smoke run used a mock encoder and retained 437 targets after eligibility checks. This comparison measures input composition. It does not estimate a change in predictive performance. No holdout was used.

## Reproducing the comparisons

The [manifest](benchmarks/manifest.json) records input and output hashes. The full study inputs are external. Use the archived per-sample `guides/<sample>/assignment.tsv` files and `alive/pooled.h5ad`, one authors' TSV per group named `gg<N>_cells.tsv` with `barcode16` and `sgID_AB`, and the two lane 4 assignments saved as `corrected5.tsv` and `corrected10.tsv`. For the latter, use the same archived lane 4 feature matrix, barcodes, feature names, feature map, library and filtered GEX cells for both runs. Run from the repository root with anndata and NumPy installed.

```bash
python docs/benchmarks/summarize.py "$ARCHIVE" "$AUTHORS" "$CORRECTED" results/comparison
```

The script writes aggregate TSVs only. It rejects duplicate identifiers, inconsistent single calls and discrepancies between the archive and pooled file. The bundled test data cover a selected, downsampled subset and cannot reproduce the full-study rates.

## Execution history

[Runtime measurements](benchmarks/runtime.tsv) and [cross-environment hashes](benchmarks/reproducibility.tsv) refer to the original 0.1.0dev run. The historical lane 4 file was identical across the three runs. Schema 2 changes the serialized output. Compare content and metadata separately across versions.

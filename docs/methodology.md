# Assignment and export

## Population

One sample represents one GEM group. Runs of that group share a barcode namespace. The filtered GEX matrix defines the population, including cells with no counted guide UMIs. Missing filtered output stops the run. Each filtered barcode must appear exactly once in the assignment table. The pipeline checks the sample IDs of the final exports against the samplesheet.

## Evidence

The guide library defines a single target per vector. Missing `vector_id` columns make each guide its own vector. If the column is present every row needs a value. Blank identifiers, repeated guide IDs, conflicting targets, malformed sequences and inconsistent feature maps stop processing.

The guide matrix counts distinct features. A feature belonging to one vector contributes once to that vector, including when several guides of the same vector share it. A feature compatible with several vectors contributes once to `ambiguous_umi` and to no vector score. Per cell, `total_guide_umi` equals the sum of the input feature row and also the sum of vector scores plus `ambiguous_umi`. Ambiguous evidence alone cannot support a single call. Excluding it can change both rankings and ratios.

## Decisions

- Zero total counted guide UMIs yields `no_guide_reads`. This describes the matrix and does not establish that no raw reads were sequenced.
- The threshold method uses the two largest vector scores. A positive top score below `min_umi`, or no attributable score, yields `unassigned`. Otherwise a top-to-second ratio at least `min_ratio` yields `single`. A smaller ratio yields `multi`, which indicates insufficient separation. The second score can be below `min_umi`. The ratio is infinite for one positive score and zero for two zero scores.
- The experimental mixture fits each vector separately within a sample. It uses a continuous extension of the Poisson mass function and a Gaussian density on positive log2(UMI + 1) observations. The resulting posterior is a model score whose calibration has not been established. Fewer than ten nonzero cells or no admissible fit triggers a count-only fallback for that vector. Fitted calls require posterior > 0.5. Fallback calls require positive counts at least `min_umi`. One accepted vector yields `single`, two or more yield `multi`, and none yields `unassigned`.
- `n_assigned` counts accepted mixture vectors. For threshold it is 1 for single, 0 for no call, and blank for multi because the ratio rule cannot count distinct assignments. A multi row may name a leading vector for inspection. Its exported label is the status when non-singles are retained.
- `assignment_source` records the rule for the reported vector (`threshold`, `mixture` or `fallback`), the threshold rule for a rejected positive score, or `none` when no rule selected a vector and no threshold score was evaluated. `fallback_used` records whether any positive vector in the cell was evaluated by fallback, even if another vector won.

The default minimum of 10 was chosen above the 99th percentile (6) of the largest historical vector score among guide-positive barcodes outside filtered GEX in lane 4. These barcodes are a proxy for background. The ratio of 3 is a heuristic. Neither choice has been independently validated across experiments. [Validation](validation.md) separates historical measurements and the corrected calculation.

## Export

Single calls enter the H5AD by default. Pooling happens after assignment, so it does not change mixture sample size. Each export is reopened and checked against [schema 2](alive_schema.md). Neither doublet removal nor mitochondrial or gene-count filtering is performed.

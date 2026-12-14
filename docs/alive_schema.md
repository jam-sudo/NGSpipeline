# ALIVE h5ad schema 2 (`alive/<sample>.h5ad`)

Produced by `bin/to_alive_h5ad.py` (`TO_ALIVE_H5AD`) from the GEX count matrix (`counts/<sample>/counts_filtered/`) and `guides/<sample>/assignment.tsv`.
Consumer: ALIVE `src/alive/data/replogle.py` (`build_index`, `ad.read_h5ad(..., backed="r")` at line 241; schema dataclass `DatasetSchema` lines 81–100; CLI `prepare` in `src/alive/cli.py` 330–397; data-card keys in ALIVE `README.md` 116–145). Read-only inspection on 2026-09-15; ALIVE code is never modified by this pipeline.

## What ALIVE requires

| Slot                                 | ALIVE requirement (source)                                                                                                                                                                                  | What this pipeline writes                                                                                              |
| ------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------- |
| `obs[perturbation_key]`              | one string/categorical column, no NaN/blank; control cells have exactly `control_value` (`replogle.py` 272–293, 403–426)                                                                                    | `obs["gene"]`, control label `non-targeting` (data card: `perturbation_key: "gene"`, `control_value: "non-targeting"`) |
| `var` index                          | non-empty unique strings when `gene_id_key` is null (`replogle.py` 298–325)                                                                                                                                 | Ensembl gene id from the kb `t2g` (data card `gene_id_key: null`); `var["gene_name"]` symbol, `var["gene_id"]` copy    |
| `.X`                                 | shape matches `var`, every value finite and ≥ 0; sparse CSR preferred; raw counts intended (`replogle.py` 331–352, 429–527; `preprocess.py` 74–99; COMPOSE writer requires integers, `fit_role.py` 605–610) | raw UMI counts, CSR `float32`, integer-valued                                                                          |
| other `obs`, `uns`, `obsm`, `layers` | ignored                                                                                                                                                                                                     | see below                                                                                                              |
| cell QC                              | none applied by ALIVE (no `mito`/`min_genes`/doublet filters in `src/alive`)                                                                                                                                | cells = bustools-filtered GEX cells with a `single` assignment                                                         |
| eligibility                          | labels with `< min_cells` cells or without an external sequence are excluded by ALIVE and recorded in `index.exclusions` (`replogle.py` 374–382)                                                            | ALIVE applies these checks. Compute label counts from `obs["gene"]`.                                                   |

## obs columns (exact, in this order)

| column                                    | dtype   | meaning                                                                                                                                | consumed by ALIVE            |
| ----------------------------------------- | ------- | -------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------- |
| `cell_barcode`                            | str     | 16-nt 10x cell barcode (single-sample obs index)                                                                                       | no (index positional only)   |
| `gene`                                    | str     | perturbation label: `target_gene` of the assigned vector, or `non-targeting`; with `--keep_nonsingle`, the status for non-single cells | **yes** (`perturbation_key`) |
| `guide_id`                                | str     | assigned vector id (`sgID_A\|sgID_B` for dual-guide libraries)                                                                         | no                           |
| `target_gene`                             | str     | target gene of the vector (same as `gene` for single cells)                                                                            | no                           |
| `assignment_status`                       | str     | `single` / `multi` / `unassigned` / `no_guide_reads`                                                                                   | no                           |
| `assignment_confidence`                   | float32 | deprecated compatibility field. Ratio for threshold scores, posterior for fitted calls, NaN for fallback or no score                   | no                           |
| `assignment_method`                       | str     | `threshold` / `mixture`                                                                                                                | no                           |
| `top1_umi`, `top2_umi`, `total_guide_umi` | int32   | guide UMI evidence from `assignment.tsv`                                                                                               | no                           |
| `sample_id`                               | str     | samplesheet `sample_id`                                                                                                                | no                           |
| `ambiguous_umi`                           | int32   | UMIs compatible with multiple vectors, already included once in `total_guide_umi`                                                      | no                           |
| `assignment_source`                       | str     | `threshold`, `mixture`, `fallback` or `none`                                                                                           | no                           |
| `assignment_ratio`                        | float32 | Ratio of the two highest attributable scores. Infinite for one positive score, zero when both are zero                                 | no                           |
| `assignment_posterior`                    | float32 | Model score for the reported fitted vector, NaN otherwise                                                                              | no                           |
| `fallback_used`                           | bool    | At least one positive vector in this cell required count-only fallback                                                                 | no                           |

### Migrating from 1.0.6

Schema 2 appends five columns and adds `uns["alive_schema"]["version"] = 2`. Check this version before using an exact column list. Older exports lack the version key. Read the ratio and posterior columns separately. The former confidence field could contain ratios for mixture fallback. The new total counts shared features once. Recompute assignments from feature matrices to obtain corrected values. Old assignment tables alone cannot recover shared counts.

## Pooled h5ad (`--pool_alive`)

`alive/pooled.h5ad` concatenates every sample of the samplesheet (same reference index required). obs columns are identical; the obs index becomes `<cell_barcode>-<sample_id>` because 10x barcodes repeat across GEM groups. `uns['alive_schema']['obs_index']`, `uns['assignment']['per_sample']` and `uns['provenance']['samples']` describe the composition. Pooling leaves the single-sample obs indices unchanged. Each h5ad has a `<id>.alive_summary.json` sidecar (cells, genes, labels, status counts, first obs ids).

## var

Index = Ensembl gene id **with version** exactly as kb writes it in `t2g.txt` / `cells_x_genes.genes.txt` (e.g. `ENSG00000008988.13`); columns `gene_id` (same), `gene_name` (symbol from `cells_x_genes.genes.names.txt`). ALIVE does not pin a versioning convention; if a downstream step needs unversioned ids, strip the suffix there.

## uns

`alive_schema` (perturbation key, control value, column list), `assignment` (status counts over all matrix cells, cells written, control cells), `provenance` (pipeline, version, sample, counts subdirectory). Workflow exports include `provenance.parameters` with chemistry, method, thresholds, library SHA256, reference basename(s) and the Nextflow commit ID when available (`local` otherwise). Reference names are identifiers only. Retain the original reference checksums separately.

## Data card for ALIVE

Data card values: `perturbation_key = "gene"`, `control_value = "non-targeting"` — the same field name and control label as the authors' h5ad ALIVE was built on, so no ALIVE-side change is needed.

```json
{
  "h5ad": "results/alive/<sample>.h5ad",
  "perturbation_key": "gene",
  "control_value": "non-targeting",
  "gene_id_key": null,
  "counts_layer": null,
  "sequences": "<from fetch_sequences.py --id-type symbol>",
  "sequence_source": "...",
  "id_mapping_version": "..."
}
```

Each export runs `bin/check_alive_schema.py <h5ad>` before publication. It checks obs columns and dtypes equal this table, `X` finite/non-negative/integer-valued, no blank `gene`, at least one `non-targeting` cell.

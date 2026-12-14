#!/usr/bin/env bash
# Exercise production defaults and pooling with two copies of the bundled sample.
set -euo pipefail
ref="${1:?prebuilt mini index}"
out="${2:?new test output directory}"
profile="${3:-docker}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
{
    head -1 assets/samplesheet_test.csv
    for sample in s1 s10; do
        printf '%s,%s,%s,%s,%s,120\n' "$sample" "$PWD"/assets/test_data/{gex_R1,gex_R2,guide_R1,guide_R2}.fastq.gz
    done
} > "$out/samples.csv"
printf 'pool_alive: true\n' > "$out/params.yml"
nextflow -log "$out/nextflow.log" run . -profile "$profile" -c tests/nextflow.config \
    --input "$out/samples.csv" --guides assets/guide_library_test.csv --chemistry 10XV3 \
    --reference_index "$ref" -params-file "$out/params.yml" --outdir "$out/results" -work-dir "$out/work"
python3 - "$out/results/alive" <<'PY'
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])
for sample, cells in [("s1", 84), ("s10", 84), ("pooled", 168)]:
    summary = json.loads((root / f"{sample}.alive_summary.json").read_text())
    assert summary["cells_written"] == cells, summary
    assert summary["pooled"] == (sample == "pooled")
    assert (root / f"{sample}.h5ad").is_file()
PY

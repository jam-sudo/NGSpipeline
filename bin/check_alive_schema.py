#!/usr/bin/env python3
"""Validate the serialized ALIVE matrix and its assignment metadata."""
import argparse
import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp

from to_alive_h5ad import OBS_COLUMNS, CONTROL_LABEL


def check(a, allow_no_controls=False):
    obs = a.obs
    if list(obs.columns) != OBS_COLUMNS or a.uns.get("alive_schema", {}).get("version") != 2:
        raise ValueError("expected ALIVE schema 2 columns")
    if not sp.isspmatrix_csr(a.X) or a.X.dtype != np.float32:
        raise ValueError("X must be CSR float32")
    data = a.X.data
    if not np.all(np.isfinite(data)) or (data < 0).any() or (data % 1 != 0).any():
        raise ValueError("X must contain finite nonnegative integer counts")
    for index in (a.obs_names, a.var_names):
        if index.empty or index.has_duplicates or (index.str.strip() == "").any():
            raise ValueError("expected unique, nonempty axis labels")
    if not np.array_equal(a.var_names, a.var["gene_id"]):
        raise ValueError("var index does not match gene_id")
    if obs["gene"].isna().any() or (obs["gene"].astype(str).str.strip() == "").any():
        raise ValueError("blank/NaN gene labels")
    for col in ("assignment_confidence", "assignment_ratio", "assignment_posterior"):
        if obs[col].dtype != np.float32:
            raise ValueError(f"{col} must be float32")
    for col in ("top1_umi", "top2_umi", "total_guide_umi", "ambiguous_umi"):
        if obs[col].dtype != np.int32 or (obs[col] < 0).any():
            raise ValueError(f"{col} must be nonnegative int32")
    meta = a.uns["assignment"]
    provenance = a.uns["provenance"]
    if "parameters" in provenance:
        params = provenance["parameters"]
        required = {"method", "min_umi", "min_ratio", "chemistry", "library", "reference", "revision"}
        if not required.issubset(params) or not (obs["assignment_method"] == params["method"]).all():
            raise ValueError("incomplete or inconsistent run parameters")
    expected = obs["cell_barcode"].astype(str)
    if provenance.get("pooled", False):
        expected = expected + "-" + obs["sample_id"].astype(str)
    if not np.array_equal(a.obs_names, expected):
        raise ValueError("obs index does not match barcodes and sample ids")
    single = obs["assignment_status"] == "single"
    if not meta["kept_nonsingle"] and not single.all():
        raise ValueError("unexpected non-single cells")
    labels = np.where(single, obs["target_gene"], obs["assignment_status"])
    if not np.array_equal(labels, obs["gene"]):
        raise ValueError("assignment label mismatch")
    if not np.array_equal(obs["total_guide_umi"] == 0, obs["assignment_status"] == "no_guide_reads"):
        raise ValueError("zero guide UMI status mismatch")
    if (obs["top2_umi"] > obs["top1_umi"]).any() or (
        obs["top1_umi"].astype(np.int64) + obs["top2_umi"] + obs["ambiguous_umi"] > obs["total_guide_umi"]
    ).any():
        raise ValueError("inconsistent UMI accounting")
    counts = meta["status_counts"]
    if sum(counts.values()) != meta["cells_in_matrix"] or meta["cells_written"] != a.n_obs:
        raise ValueError("cell totals disagree")
    for status, n in counts.items():
        expected_n = n if meta["kept_nonsingle"] or status == "single" else 0
        if (obs["assignment_status"] == status).sum() != expected_n:
            raise ValueError(f"status count mismatch: {status}")
    posterior = obs["assignment_posterior"]
    source = obs["assignment_source"]
    if not np.array_equal(posterior.notna(), source == "mixture") or not posterior.dropna().between(0, 1).all():
        raise ValueError("invalid mixture posterior")
    if not source.isin(["threshold", "mixture", "fallback", "none"]).all() or (single & (source == "none")).any():
        raise ValueError("invalid assignment source")
    if obs["fallback_used"].dtype != bool or ((source == "fallback") & ~obs["fallback_used"]).any():
        raise ValueError("invalid fallback flag")
    confidence = np.where(source == "threshold", obs["assignment_ratio"], posterior)
    if not np.allclose(confidence, obs["assignment_confidence"], equal_nan=True):
        raise ValueError("assignment confidence does not match its source")
    controls = int((obs["gene"] == CONTROL_LABEL).sum())
    if controls != meta["control_cells"]:
        raise ValueError("control cell count mismatch")
    if not controls and not allow_no_controls:
        raise ValueError("no non-targeting control cells")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    parser.add_argument("--allow-no-controls", action="store_true")
    args = parser.parse_args()
    matrix = ad.read_h5ad(args.path)
    try:
        check(matrix, args.allow_no_controls)
    except (KeyError, ValueError) as exc:
        sys.exit(f"ALIVE schema error: {exc}")
    print(f"{args.path}: schema OK, {matrix.n_obs} cells x {matrix.n_vars} genes")

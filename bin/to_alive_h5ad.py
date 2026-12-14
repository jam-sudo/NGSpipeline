#!/usr/bin/env python3
"""Export filtered GEX counts and guide assignments to a single or pooled ALIVE H5AD."""
import argparse
import base64
import csv
import json
import os
import sys
import numpy as np
import scipy.sparse as sp
import anndata as ad
import pandas as pd

OBS_COLUMNS = ["cell_barcode", "gene", "guide_id", "target_gene", "assignment_status", "assignment_confidence", "assignment_method",
               "top1_umi", "top2_umi", "total_guide_umi", "sample_id", "ambiguous_umi",
               "assignment_source", "assignment_ratio", "assignment_posterior", "fallback_used"]
CONTROL_LABEL = "non-targeting"


def read_mtx_csr(path, n_rows, n_cols):
    rows, cols, vals = [], [], []
    with open(path) as f:
        header = None
        for line in f:
            if line.startswith("%"):
                continue
            p = line.split()
            if header is None:
                header = tuple(int(x) for x in p[:3]); continue
            rows.append(int(p[0]) - 1); cols.append(int(p[1]) - 1); vals.append(float(p[2]))
    if header != (n_rows, n_cols, len(vals)):
        sys.exit(f"matrix header {header} does not match {n_rows} barcodes x {n_cols} genes")
    X = sp.csr_matrix((np.asarray(vals, dtype=np.float32), (rows, cols)), shape=(n_rows, n_cols))
    X.sum_duplicates()
    return X


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts-dir", required=True, nargs="+", help="kb count output directories with counts_filtered/")
    ap.add_argument("--assignment", required=True, nargs="+", help="assignment.tsv file(s) from guide_assign.py, one per --counts-dir")
    ap.add_argument("--sample", required=True, nargs="+", help="sample id(s), one per --counts-dir; the h5ad is pooled when more than one")
    ap.add_argument("--keep-nonsingle", action="store_true", help="keep all non-single cells with gene = status (default: exclude)")
    ap.add_argument("--pipeline-version", default="")
    ap.add_argument("--metadata", help="base64-encoded run metadata")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    if not (len(a.sample) == len(a.counts_dir) == len(a.assignment)):
        sys.exit("--sample, --counts-dir and --assignment must have the same number of entries")
    if len(set(a.sample)) != len(a.sample):
        sys.exit("duplicate sample ids")
    pooled = len(a.sample) > 1
    if pooled:
        for sid, cd, at in zip(a.sample, a.counts_dir, a.assignment):
            if os.path.basename(os.path.normpath(cd)) != f"{sid}.count" or os.path.basename(at) != f"{sid}.assignment.tsv":
                sys.exit(f"pooling: counts dir {cd} / assignment {at} do not belong to sample {sid} (positional mismatch)")
    keep_all, obs_all, var_ref, sub_used = [], [], None, []
    status_total = {"single": 0, "multi": 0, "unassigned": 0, "no_guide_reads": 0}
    per_sample = {}
    for sid, cdir, apath in zip(a.sample, a.counts_dir, a.assignment):
        sub = "counts_filtered"
        sub_used.append(sub)
        d = os.path.join(cdir, sub)
        barcodes = [l.strip() for l in open(os.path.join(d, "cells_x_genes.barcodes.txt"))]
        gene_ids = [l.strip() for l in open(os.path.join(d, "cells_x_genes.genes.txt"))]
        names_path = os.path.join(d, "cells_x_genes.genes.names.txt")
        gene_names = [l.strip() for l in open(names_path)] if os.path.exists(names_path) else list(gene_ids)
        X = read_mtx_csr(os.path.join(d, "cells_x_genes.mtx"), len(barcodes), len(gene_ids))
        var = pd.DataFrame({"gene_id": gene_ids, "gene_name": gene_names}, index=pd.Index(gene_ids, name=None))
        if var.index.has_duplicates or "" in gene_ids:
            sys.exit(f"blank or duplicate gene ids in the count matrix of {sid}")
        if var_ref is None:
            var_ref = var
        elif not var.index.equals(var_ref.index):
            sys.exit(f"pooling: gene index of {sid} differs from {a.sample[0]} (same reference index required)")

        assign = {}
        with open(apath) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["cell_barcode"] in assign:
                    sys.exit(f"duplicate assignment barcode in {sid}")
                assign[r["cell_barcode"]] = r
        if len(barcodes) != len(assign) or set(barcodes) != set(assign):
            sys.exit(f"assignment barcodes do not match filtered GEX barcodes in {sid}")
        status_counts = {"single": 0, "multi": 0, "unassigned": 0, "no_guide_reads": 0}
        keep_idx, obs_rows = [], []
        for i, b in enumerate(barcodes):
            r = assign[b]
            st, gid, gene = r["status"], r["guide_id"], r["target_gene"]
            method, source = r["method"], r["assignment_source"]
            ratio = float(r["ratio"])
            posterior = float(r["posterior"] or "nan")
            conf = ratio if source == "threshold" else posterior
            t1, t2 = int(r["top1_umi"]), int(r["top2_umi"])
            tot, ambiguous = int(r["total_guide_umi"]), int(r["ambiguous_umi"])
            if st not in status_counts or (st == "no_guide_reads") != (tot == 0):
                sys.exit(f"invalid status for {sid}/{b}")
            if not 0 <= t2 <= t1 or ambiguous < 0 or t1 + t2 + ambiguous > tot:
                sys.exit(f"invalid UMI accounting for {sid}/{b}")
            status_counts[st] += 1
            if st != "single" and not a.keep_nonsingle:
                continue
            label = gene if st == "single" else st
            if st == "single" and (not label.strip() or not gid.strip()):
                sys.exit(f"cell {b} is single but has an empty target_gene")
            keep_idx.append(i)
            obs_rows.append([b, label, gid, gene, st, conf, method, t1, t2, tot, sid, ambiguous,
                             source, ratio, posterior, bool(int(r["fallback_used"]))])
        for k, v in status_counts.items():
            status_total[k] = status_total.get(k, 0) + v
        per_sample[sid] = {"status_counts": status_counts, "cells_in_matrix": len(barcodes), "cells_written": len(keep_idx), "counts_subdir": sub}
        if keep_idx:
            keep_all.append(X[keep_idx, :]); obs_all.extend(obs_rows)
    if not obs_all:
        sys.exit("no cells left after filtering")
    obs = pd.DataFrame(obs_all, columns=OBS_COLUMNS)
    index = obs["cell_barcode"] + "-" + obs["sample_id"] if pooled else obs["cell_barcode"]
    obs.index = pd.Index(index.astype(str).values, name=None)
    if obs.index.has_duplicates:
        sys.exit("duplicate cell ids after pooling")
    for c in ("gene", "guide_id", "target_gene", "assignment_status", "assignment_method", "sample_id"):
        obs[c] = obs[c].astype(str)
    for c in ("assignment_confidence", "assignment_ratio", "assignment_posterior"):
        obs[c] = obs[c].astype(np.float32)
    for c in ("top1_umi", "top2_umi", "total_guide_umi", "ambiguous_umi"):
        obs[c] = obs[c].astype(np.int32)
    var = var_ref
    Xall = keep_all[0] if len(keep_all) == 1 else sp.vstack(keep_all, format="csr")
    adata = ad.AnnData(X=Xall, obs=obs, var=var)
    adata.uns["alive_schema"] = {"version": 2, "perturbation_key": "gene", "control_value": CONTROL_LABEL, "obs_columns": OBS_COLUMNS,
                                 "var_index": "gene_id (Ensembl, as in the kb t2g)", "X": "raw UMI counts, CSR float32, integer-valued"}
    if pooled:
        adata.uns["alive_schema"]["obs_index"] = "<barcode>-<sample_id>"
    adata.uns["assignment"] = {"status_counts": status_total, "cells_in_matrix": sum(v["cells_in_matrix"] for v in per_sample.values()),
                               "cells_written": adata.n_obs, "kept_nonsingle": bool(a.keep_nonsingle),
                               "control_cells": int((obs["gene"] == CONTROL_LABEL).sum())}
    if pooled:
        adata.uns["assignment"]["per_sample"] = per_sample
    adata.uns["provenance"] = {"pipeline": "jam-sudo/ngspipeline", "version": a.pipeline_version, "sample": a.sample[0], "counts_subdir": sub_used[0]}
    if pooled:
        adata.uns["provenance"].update({"sample": "pooled", "samples": list(a.sample), "counts_subdir": sub_used, "pooled": True})
    if a.metadata:
        adata.uns["provenance"]["parameters"] = json.loads(base64.b64decode(a.metadata))
    status_counts = status_total
    adata.write_h5ad(a.out)
    summary = {"cells_written": int(adata.n_obs), "genes": int(adata.n_vars), "samples": list(a.sample), "pooled": pooled,
               "obs_index": "<barcode>-<sample_id>" if pooled else "<barcode>", "obs_ids_head": list(map(str, adata.obs_names[:8])),
               "status_counts": status_counts, "control_cells": adata.uns["assignment"]["control_cells"],
               "perturbation_labels": int(obs["gene"].nunique())}
    json.dump(summary, open(os.path.splitext(a.out)[0] + ".alive_summary.json", "w"), indent=1, sort_keys=True)
    msg = (f"[to_alive_h5ad] {'pooled ' + str(len(a.sample)) + ' samples' if pooled else a.sample[0]}: wrote {adata.n_obs} cells x {adata.n_vars} genes to {a.out}; "
           f"status counts {status_counts}; control cells {adata.uns['assignment']['control_cells']}; perturbation labels {obs['gene'].nunique()}")
    print(msg); print(msg, file=sys.stderr)


if __name__ == "__main__":
    main()

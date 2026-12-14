"""Recompute aggregate comparisons without exporting cell identifiers."""
import argparse
import csv
from pathlib import Path

import anndata as ad
import numpy as np


def read_table(path, key):
    with path.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    table = {r[key]: r for r in rows}
    if not table or len(table) != len(rows) or "" in table:
        raise ValueError(f"missing or duplicate ids in {path}")
    return table


def compare(lane, mode, minimum, calls, authors):
    common = calls.keys() & authors.keys()
    single = set()
    for b, row in calls.items():
        top, second = int(row["top1_umi"]), int(row["top2_umi"])
        if row["method"] != "threshold":
            raise ValueError("expected threshold assignments")
        if top >= minimum and top >= 3 * second:
            single.add(b)
        if mode == "legacy_replay":
            continue
        if b in single and (not row["guide_id"] or row["guide_id"] != row["top1_guide_id"]):
            raise ValueError(f"inconsistent single vector in lane {lane}")
        if (b in single) != (row["status"] == "single"):
            raise ValueError(f"inconsistent status in lane {lane}")
    matched = sum(calls[b]["top1_guide_id"] == authors[b]["sgID_AB"] for b in common & single)
    return [mode, minimum, lane, len(authors), len(calls), len(common), len(single),
            len(common & single), matched, len(single - common)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("authors", type=Path)
    parser.add_argument("corrected", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    pooled = ad.read_h5ad(args.archive / "alive/pooled.h5ad", backed="r")
    rows, reference_ids = [], set()
    if not pooled.obs_names.is_unique:
        raise ValueError("duplicate pooled ids")
    for lane in range(1, 13):
        sample = f"replogle_k562_essential_lane{lane}"
        authors = read_table(args.authors / f"gg{lane}_cells.tsv", "barcode16")
        calls = read_table(args.archive / "guides" / sample / "assignment.tsv", "cell_barcode")
        reference_ids.update(f"{b}-{sample}" for b in authors)
        expected = {f"{b}-{sample}": r["guide_id"] for b, r in calls.items() if r["status"] == "single"}
        actual = pooled.obs.loc[pooled.obs["sample_id"] == sample, "guide_id"].to_dict()
        if expected != actual:
            raise ValueError(f"pooled assignments differ for {sample}")
        rows.append(compare(lane, "archive", 5, calls, authors))
        rows.append(compare(lane, "legacy_replay", 10, calls, authors))
        if lane == 4:
            for minimum in (5, 10):
                corrected = read_table(args.corrected / f"corrected{minimum}.tsv", "cell_barcode")
                if corrected.keys() != calls.keys():
                    raise ValueError("lane 4 barcode mismatch")
                rows.append(compare(lane, "corrected", minimum, corrected, authors))
    if pooled.n_obs != sum(row[6] for row in rows if row[0] == "archive"):
        raise ValueError("unexpected samples in pooled file")
    with (args.out / "concordance.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["mode", "min_umi", "lane", "authors", "gex", "common", "single",
                         "common_single", "same_vector", "outside_authors"])
        writer.writerows(rows)
    common = pooled.obs_names.isin(reference_ids)
    with (args.out / "population_summary.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["population", "cells", "controls", "labels", "targets_ge_64", "median_gex_umi"])
        totals = np.concatenate([np.asarray(pooled.X[i:i+1000].sum(axis=1)).ravel()
                                 for i in range(0, pooled.n_obs, 1000)])
        for name, mask in [("common", common), ("outside_authors", ~common), ("all", np.ones_like(common))]:
            labels = pooled.obs.loc[mask, "gene"]
            writer.writerow([name, len(labels), (labels == "non-targeting").sum(), labels.nunique(),
                             (labels.value_counts().drop("non-targeting", errors="ignore") >= 64).sum(), np.median(totals[mask])])
    pooled.file.close()


if __name__ == "__main__":
    main()

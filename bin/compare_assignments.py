#!/usr/bin/env python3
"""Compare the pipeline's per-cell guide assignment with the authors' published identities.

Inputs: assignment.tsv (guide_assign.py), the authors' per-cell table for the same GEM group
(barcode16, sgID_AB, gene; e.g. extracted from the published h5ad obs), and optionally the GEX
matrix barcodes (unfiltered / filtered) to classify cells the pipeline did not call.
Output: a markdown table of concordance and a categorised discordance table. Thresholds are not
tuned to these numbers; they are findings.

Categories for cells in both tables (authors' call is always a single vector):
  concordant            pipeline single, same vector
  concordant_gene       pipeline single, different vector but same target gene (shared protospacer / paralog)
  discordant_vector     pipeline single, different vector and gene
  multi_pipeline        pipeline multi (authors single): top-1 is the authors' vector or not (sub-flag)
  unassigned_threshold  pipeline unassigned with top-1 == authors' vector but top-1 UMI < min_umi (threshold boundary)
  unassigned_other      pipeline unassigned, other reason
  no_guide_reads        no counted guide UMIs
Cells only in the authors' table: not_called_by_pipeline (barcode absent from the GEX filtered matrix)
or filtered_by_pipeline (present in unfiltered but not in filtered). Cells only in the pipeline: not_in_authors.
"""
import argparse, csv, collections


def read_calls(path, key):
    with open(path) as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    calls = {r[key]: r for r in rows}
    if not calls or len(calls) != len(rows) or "" in calls:
        raise ValueError(f"empty table or missing/duplicate barcodes in {path}")
    return calls


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assignment", required=True)
    ap.add_argument("--authors", required=True, help="TSV with columns barcode16, sgID_AB, gene")
    ap.add_argument("--unfiltered-barcodes", help="GEX counts_unfiltered barcodes.txt")
    ap.add_argument("--filtered-barcodes", help="GEX counts_filtered barcodes.txt")
    ap.add_argument("--min-umi", type=float, required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--out", required=True, help="markdown report")
    ap.add_argument("--discordant-out", help="TSV of every non-concordant cell")
    a = ap.parse_args()

    pipe = read_calls(a.assignment, "cell_barcode")
    auth = read_calls(a.authors, "barcode16")
    unf = set(l.strip() for l in open(a.unfiltered_barcodes)) if a.unfiltered_barcodes else None
    filt = set(l.strip() for l in open(a.filtered_barcodes)) if a.filtered_barcodes else set(pipe)

    cats = collections.Counter()
    rows = []
    common = set(pipe) & set(auth)
    for b in sorted(common):
        p, q = pipe[b], auth[b]
        av, ag = q["sgID_AB"], q["gene"]
        st = p["status"]; pv = p["guide_id"]; pg = p["target_gene"]; t1 = float(p["top1_umi"]); top2 = p.get("top2_guide_id", "")
        top1v = p.get("top1_guide_id", "") or pv
        if st == "single":
            cat = "concordant" if pv == av else ("concordant_gene" if pg == ag else "discordant_vector")
        elif st == "multi":
            cat = "multi_pipeline_top1_matches" if top1v == av else ("multi_pipeline_top2_matches" if top2 == av else "multi_pipeline_other")
        elif st == "no_guide_reads":
            cat = st
        elif st == "unassigned":
            cat = "unassigned_threshold" if (p["method"] == "threshold" and top1v == av and 0 < t1 < a.min_umi) else "unassigned_other"
        else:
            raise ValueError(f"unknown status: {st}")
        cats[cat] += 1
        if cat != "concordant":
            rows.append([b, cat, av, ag, st, pv or top1v, pg, p["top1_umi"], p["top2_umi"], p["ratio"], top2])
    for b in sorted(set(auth) - set(pipe)):
        if unf is not None and b in unf and b not in filt:
            cat = "filtered_by_pipeline"
        else:
            cat = "not_called_by_pipeline"
        cats[cat] += 1
        rows.append([b, cat, auth[b]["sgID_AB"], auth[b]["gene"], "", "", "", "", "", "", ""])
    cats["not_in_authors"] = len(set(pipe) - set(auth))
    n_common = len(common)
    single = sum(1 for b in common if pipe[b]["status"] == "single")
    conc = cats["concordant"]
    def percent(count, total):
        return f"{100*count/total:.2f}%" if total else "n/a"

    with open(a.out, "w") as o:
        o.write(f"## Guide assignment vs authors {a.label}\n\n")
        o.write(f"| quantity | value |\n| --- | --- |\n")
        o.write(f"| authors' cells (GEM group) | {len(auth)} |\n| pipeline cells (GEX filtered) | {len(pipe)} |\n| common barcodes | {n_common} |\n")
        o.write(f"| pipeline single among common | {single} ({percent(single, n_common)}) |\n")
        o.write(f"| concordant (single, same vector) | {conc} = {percent(conc, n_common)} of common, {percent(conc, single)} of common singles |\n")
        o.write(f"| concordant at gene level (same target gene) | {conc + cats['concordant_gene']} ({percent(conc + cats['concordant_gene'], n_common)} of common) |\n\n")
        o.write("| category | cells | % of common |\n| --- | --- | --- |\n")
        for k, v in sorted(cats.items(), key=lambda kv: -kv[1]):
            outside = k in {"not_in_authors", "not_called_by_pipeline", "filtered_by_pipeline"}
            share = "n/a" if outside else percent(v, n_common)
            o.write(f"| {k} | {v} | {share} |\n")
    if a.discordant_out:
        with open(a.discordant_out, "w", newline="") as o:
            w = csv.writer(o, delimiter="\t", lineterminator="\n")
            w.writerow(["cell_barcode", "category", "authors_vector", "authors_gene", "pipeline_status", "pipeline_vector", "pipeline_gene", "top1_umi", "top2_umi", "ratio", "top2_vector"])
            w.writerows(rows)
    print(open(a.out).read())


if __name__ == "__main__":
    main()

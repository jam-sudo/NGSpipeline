#!/usr/bin/env python3
"""Validate the library and write one kite feature per distinct sequence."""
import csv
import sys


def read_library(path):
    vectors, genes, sequences = {}, {}, {}
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        required = {"guide_id", "target_gene", "protospacer"}
        fields = reader.fieldnames or []
        if not required.issubset(fields) or len(fields) != len(set(fields)):
            raise ValueError(f"expected distinct columns including {sorted(required)}")
        for r in reader:
            line = f"{path}:{reader.line_num}"
            if None in r or None in r.values():
                raise ValueError(f"{line}: inconsistent column count")
            gid = r["guide_id"].strip()
            gene = r["target_gene"].strip()
            vector = r.get("vector_id", gid).strip()
            seq = r["protospacer"].strip().upper()
            if not gid or not gene or not vector:
                raise ValueError(f"{line}: blank guide_id, target_gene or vector_id")
            if ";" in gid or any(c.isspace() for c in gid) or any(c in gene + vector for c in "\t\r\n"):
                raise ValueError(f"{line}: invalid identifier or label")
            if len(seq) != 20 or set(seq) - set("ACGT"):
                raise ValueError(f"{line}: expected a 20-nt ACGT protospacer for {gid}")
            if gid in vectors:
                raise ValueError(f"{line}: duplicate guide_id {gid}")
            if vector in genes and genes[vector] != gene:
                raise ValueError(f"{line}: conflicting target_gene for vector {vector}")
            vectors[gid] = vector
            genes[vector] = gene
            sequences.setdefault(seq, []).append(gid)
    if not vectors:
        raise ValueError("empty guide library")
    return vectors, genes, sequences


def write_index(path):
    vectors, genes, sequences = read_library(path)
    names = set()
    with open("features.tsv", "w") as features, open("feature_map.tsv", "w") as mapping:
        mapping.write("feature\tguide_ids\ttarget_genes\n")
        for seq, ids in sequences.items():
            ids = sorted(ids)
            name = "+".join(ids)
            if name in names:
                raise ValueError(f"duplicate feature name {name}")
            names.add(name)
            targets = sorted({genes[vectors[g]] for g in ids})
            features.write(f"{seq}\t{name}\n")
            mapping.write(f"{name}\t{';'.join(ids)}\t{';'.join(targets)}\n")


if __name__ == "__main__":
    try:
        write_index(sys.argv[1])
    except ValueError as exc:
        sys.exit(str(exc))

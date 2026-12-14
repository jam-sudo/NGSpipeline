"""Regression tests for assignment accounting and export."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import anndata as ad
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from check_alive_schema import check
from guide_library import read_library


class IntegrityTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.d = Path(temp.name)
        self.header = "guide_id,target_gene,protospacer,vector_id\n"
        self.guides = ["a,X," + "A" * 20 + ",v1", "b,Y," + "A" * 20 + ",v2",
                       "c,X," + "C" * 20 + ",v1", "d,Y," + "G" * 20 + ",v2"]
        self.library = self.d / "guides.csv"

    def script(self, name, *args, error=None):
        proc = subprocess.run([sys.executable, ROOT / "bin" / name, *args], cwd=self.d,
                              capture_output=True, text=True)
        if error:
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn(error, proc.stderr)
        else:
            self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_invalid_libraries(self):
        a, b, c, d = self.guides
        for rows in [[], [a, a], [a, b.replace("v2", "v1")], [c.replace(",X,", ", ,")],
                     [d.replace("v2", " ")], [c.replace("C", "N")], [a[:-3]]]:
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                self.library.write_text(self.header + "\n".join(rows))
                read_library(self.library)

    def assign(self, guides, method="threshold"):
        self.library.write_text(self.header + "\n".join(guides))
        self.script("guide_library.py", self.library)
        (self.d / "features").write_text("a+b\nc\nd\n")
        (self.d / "barcodes").write_text("c1\nc2\nc3\n")
        (self.d / "cells").write_text("c1\nc2\nc3\nc4\n")
        (self.d / "counts").write_text("3 3 6\n1 1 12\n2 1 6\n2 2 10\n2 3 4\n3 1 8\n3 2 15\n")
        self.script("guide_assign.py", "--library", self.library, "--feature-map", "feature_map.tsv",
                    "--features", "features", "--mtx", "counts", "--barcodes", "barcodes", "--cells", "cells",
                    "--min-umi", "10", "--min-ratio", "3", "--method", method,
                    "--out", "assignment.tsv", "--summary", "summary.tsv")
        with (self.d / "assignment.tsv").open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def test_conservation_and_order(self):
        rows = self.assign(self.guides)
        self.assertEqual(rows, self.assign(reversed(self.guides)))
        self.assertEqual([int(r["total_guide_umi"]) for r in rows], [12, 20, 23, 0])
        self.assertEqual([int(r["ambiguous_umi"]) for r in rows], [12, 6, 8, 0])
        self.assertEqual([r["status"] for r in rows], ["unassigned", "multi", "single", "no_guide_reads"])
        self.assertEqual(rows[1]["n_assigned"], "")
        self.assertEqual(rows[2]["top1_umi"], "15")

    def test_same_vector_shared_sequence(self):
        guides = self.guides.copy()
        guides[1] = guides[1].replace("v2", "v1").replace(",Y,", ",X,")
        first = self.assign(guides)[0]
        self.assertEqual((first["total_guide_umi"], first["ambiguous_umi"], first["top1_umi"]), ("12", "0", "12"))

    def test_comparison_denominators(self):
        self.assign(self.guides)
        authors = self.d / "authors.tsv"
        header = "barcode16\tsgID_AB\tgene\n"
        authors.write_text(header + "c3\tv1\tX\nc4\tv1\tX\nmissing\tv1\tX\n")
        args = ["--assignment", "assignment.tsv", "--authors", authors, "--min-umi", "10", "--out", "report.md"]
        self.script("compare_assignments.py", *args)
        report = (self.d / "report.md").read_text()
        self.assertIn("50.00% of common, 100.00% of common singles", report)
        self.assertIn("| no_guide_reads | 1 | 50.00% |", report)
        self.assertIn("| not_in_authors | 2 | n/a |", report)
        self.assertIn("| not_called_by_pipeline | 1 | n/a |", report)
        authors.write_text(header + "c3\tv1\tX\nc3\tv1\tX\n")
        self.script("compare_assignments.py", *args, error="duplicate barcodes")

    def test_fallback_export(self):
        rows = self.assign(self.guides, "mixture")
        self.assertEqual(rows[1]["assignment_source"], "fallback")
        counts = ROOT / "tests/data/alive_synthetic/s1.count"
        self.script("to_alive_h5ad.py", "--sample", "s1", "--counts-dir", counts,
                    "--assignment", "assignment.tsv", "--keep-nonsingle", "--out", "out.h5ad")
        a = ad.read_h5ad(self.d / "out.h5ad")
        check(a, allow_no_controls=True)
        self.assertTrue(np.isnan(a.obs.loc["c2", "assignment_confidence"]))
        self.assertEqual(a.obs.loc["c2", "assignment_ratio"], 2.5)
        self.assertTrue(a.obs.loc["c2", "fallback_used"])
        a.obs.loc["c2", "assignment_posterior"] = 2.5
        with self.assertRaisesRegex(ValueError, "posterior"):
            check(a, allow_no_controls=True)

    def test_missing_filtered_or_assignment(self):
        (self.d / "counts_unfiltered").mkdir()
        args = ["--sample", "s1", "--assignment", "assignment.tsv", "--out", "out.h5ad"]
        self.script("to_alive_h5ad.py", "--counts-dir", self.d, *args, error="counts_filtered")
        (self.d / "assignment.tsv").write_text("cell_barcode\n")
        self.script("to_alive_h5ad.py", "--counts-dir", ROOT / "tests/data/alive_synthetic/s1.count",
                    *args, error="assignment barcodes")


if __name__ == "__main__":
    unittest.main()

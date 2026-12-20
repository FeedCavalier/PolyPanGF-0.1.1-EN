"""Regression tests for group stability, membership comparison and figure exports."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from polypangf.audit import compare, stability
from polypangf.core import Runner, read_tsv, write_tsv
from polypangf.outputs import audit_report_inputs, report


class AuditTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.pan = self.root / "pan"
        self.pan.mkdir()

    @patch("polypangf.audit.plot_stability")
    def test_missing_data_bounds_and_alternate_assemblies(self, _plot):
        write_tsv(self.pan / "presence.tsv",
                  [{"group": "g", "A": "1", "B": "1", "C": ""}],
                  ["group", "A", "B", "C"])
        rows = [
            {"group": "g", "dataset": dataset, "species": species, "observed_copies": copies}
            for dataset, species, copies in [("a1", "A", 1), ("a2", "A", 0),
                                                ("b1", "B", 1), ("c1", "C", "")]
        ]
        write_tsv(self.pan / "copy_representation.tsv", rows, list(rows[0]))
        summary = stability(self.root, self.root, "species", .9)
        self.assertEqual(summary["scenarios"], 5)
        row = read_tsv(self.root / "group_stability.tsv")[0]
        self.assertEqual(row["observed_class"], "Core")
        self.assertEqual(row["possible_complete_panel_classes"], "Shell;Core")
        self.assertEqual(row["single_assembly_changes"], "1")

    @patch("polypangf.audit.plot_comparison")
    def test_split_and_merge_under_different_group_names(self, _plot):
        loci = [{"uid": f"p{i}", "dataset": "D", "gene_id": f"gene{i}",
                 "protein_id": f"p{i}", "group": group}
                for i, group in enumerate(("A", "A", "B", "B", "C"))]
        write_tsv(self.pan / "loci.tsv", loci, list(loci[0]))
        assignments = [{"group": group, "dataset": "D", "gene_id": f"gene{i}"}
                       for i, group in enumerate(("X", "Y", "X", "Y", "Z"))]
        alternate = self.root / "alternate.tsv"
        write_tsv(alternate, assignments, list(assignments[0]))
        result = compare(self.root, self.root, alternate)
        self.assertEqual(result["exact_matches"], 1)
        self.assertEqual(result["shared_same_group_pairs"], 0)
        self.assertEqual(result["baseline_only_same_group_pairs"], 2)
        self.assertEqual(result["alternate_only_same_group_pairs"], 2)
        rows = read_tsv(self.root / "group_patterns.tsv")
        self.assertEqual(sum(row["pattern"] == "split" for row in rows), 2)
        self.assertEqual(sum(row["pattern"] == "merge" for row in rows), 2)


class ReportAuditTests(unittest.TestCase):
    def test_report_links_live_audit_and_explains_stale_inputs(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            result = root / "results"
            upstream = root / "input.tsv"
            upstream.write_text("original")
            cfg = {"output": str(result)}

            def audit(dest):
                for name in ("occupancy_stability.png", "occupancy_stability.pdf", "group_stability.tsv"):
                    (dest / name).write_bytes(b"fixture")

            Runner(cfg).run("stability", audit, [upstream], {})
            dest = root / "report"
            dest.mkdir()
            self.assertIn(upstream.resolve(), audit_report_inputs(result))
            self.assertEqual(report(cfg, dest)["audit_sections"], ["stability"])
            self.assertIn("../stability/group_stability.tsv", (dest / "report.html").read_text())
            upstream.write_text("edited")
            self.assertEqual(report(cfg, dest)["audit_sections"], [])
            self.assertIn("Audit inputs changed", (dest / "report.html").read_text())
            self.assertNotIn("../stability/group_stability.tsv", (dest / "report.html").read_text())

    def test_atlas_precedes_analysis_and_standalone_panels_are_collapsed(self):
        import json
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            plot = root / "plot"
            plot.mkdir()
            (plot / "figures.json").write_text(json.dumps([
                {"file": "accumulation", "title": "Accumulation"},
                {"file": "expression", "title": "Expression"},
                {"file": "pan_family_atlas", "title": "Atlas"},
            ]))
            dest = root / "report"
            dest.mkdir()
            report({"output": str(root)}, dest)
            html = (dest / "report.html").read_text(encoding="utf-8")
            self.assertLess(html.index("pan_family_atlas.png"), html.index("expression.png"))
            self.assertLess(html.index('<details id="standalone-panels">'), html.index("accumulation.png"))
            self.assertIn("pan_family_atlas.svg", html)

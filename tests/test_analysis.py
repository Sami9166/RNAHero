import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from rnahero.analysis import Cohort, _candidate_ranking, _edger_complete, _ensembl_for_symbols, _go_gene_sets, _top_five, _validation_gene, run_edger, run_pipeline, score_gene



class WorkflowTests(unittest.TestCase):
    def write_csv(self, path: Path, header: list[str], rows: list[list[object]]) -> None:
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(header)
            writer.writerows(rows)

    def test_edger_writes_results_and_locked_validation_scores(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            cohorts = []
            for name, shift in (("dev1", 0), ("dev2", 2)):
                counts = root / f"{name}_counts.csv"
                samples = root / f"{name}_samples.csv"
                self.write_csv(counts, ["gene_id", "c1", "c2", "c3", "k1", "k2", "k3"], [["GENE1", 10 + shift, 12 + shift, 11 + shift, 100 + shift, 105 + shift, 98 + shift], ["GENE2", 50, 52, 49, 51, 50, 52], ["GENE3", 3, 4, 3, 5, 4, 3]])
                self.write_csv(samples, ["sample_id", "group"], [["c1", "control"], ["c2", "control"], ["c3", "control"], ["k1", "case"], ["k2", "case"], ["k3", "case"]])
                cohorts.append(Cohort(name, counts, samples))

            outputs = root / "outputs"
            for cohort in cohorts:
                run_edger(cohort, outputs / cohort.name / "edgeR")
            score = score_gene("GENE1", 1.0, cohorts[0], cohorts[1], outputs)
            self.assertEqual(score["cohort"], "dev2")
            self.assertGreaterEqual(float(score["auc"]), 0.5)
            self.assertTrue((outputs / "dev1" / "edgeR" / "edger_results.csv").is_file())

    def test_validation_gene_maps_symbols_and_ensembl_ids(self) -> None:
        self.assertEqual(_validation_gene("A1BG", {"ENSG00000121410": {}}, {"A1BG": "ENSG00000121410"}, {}), "ENSG00000121410")
        self.assertEqual(_validation_gene("ENSG00000121410", {"A1BG": {}}, {}, {"ENSG00000121410": "A1BG"}), "A1BG")

    def test_ensembl_mapping_reuses_local_cache(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            cache = root / ".rnahero" / "ensembl_gene_id_cache.json"
            cache.parent.mkdir()
            cache.write_text('{"symbol_to_ensembl":{"A1BG":"ENSG00000121410"},"ensembl_to_symbol":{}}', encoding="utf-8")
            with patch("rnahero.analysis.Path.cwd", return_value=root), patch("rnahero.analysis.urlopen") as request:
                self.assertEqual(_ensembl_for_symbols(["A1BG"]), {"A1BG": "ENSG00000121410"})
            request.assert_not_called()

    def test_ensembl_timeout_keeps_directly_matched_analysis_running(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            with patch("rnahero.analysis.Path.cwd", return_value=Path(temporary)), patch("rnahero.analysis.urlopen", side_effect=TimeoutError):
                self.assertEqual(_ensembl_for_symbols(["NOT_IN_CACHE"]), {})

    def test_edger_complete_requires_both_result_files(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            (output / "edger_results.csv").write_text("", encoding="utf-8")
            self.assertFalse(_edger_complete(output))
            (output / "logcpm.csv").write_text("", encoding="utf-8")
            self.assertTrue(_edger_complete(output))

    def test_candidate_ranking_uses_lowest_validation_auc_as_score(self) -> None:
        grouped = {("dev", "GENE1"): [
            {"cohort": "test1", "direction": 1.0, "auc": 0.9, "sensitivity": 0.8, "specificity": 0.7},
            {"cohort": "test2", "direction": 1.0, "auc": 0.8, "sensitivity": 0.9, "specificity": 0.8},
        ]}
        ranking = _candidate_ranking(grouped, 0.8, 0.7, 0.7)
        self.assertEqual((ranking[0]["rank"], ranking[0]["min_auc"], ranking[0]["passed"]), (1, 0.8, True))

    @patch("rnahero.analysis._groups", return_value={})
    @patch("rnahero.analysis._logcpm", return_value={})
    @patch("rnahero.analysis._candidates", return_value=[])
    @patch("rnahero.analysis._edger_complete", return_value=True)
    @patch("rnahero.analysis.run_edger")
    def test_development_phase_does_not_read_external_cohort(self, run, complete, candidates, logcpm, groups) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            config = {
                "output_dir": str(root / "analysis"),
                "validation_output_dir": str(root / "validation"),
                "development": [
                    {"name": name, "counts": str(root / f"{name}.csv"), "samples": str(root / f"{name}_samples.csv")}
                    for name in ("dev1", "dev2", "dev3")
                ],
                "external": {"name": "external", "counts": str(root / "external.csv"), "samples": str(root / "external_samples.csv")},
            }
            config_path = root / "config.json"
            config_path.write_text(json.dumps(config), encoding="utf-8")

            report = run_pipeline(config_path, include_external=False)

        self.assertFalse(report["external_evaluated"])
        self.assertEqual(report["external_validation"], [])
        self.assertEqual(logcpm.call_count, 3)
        run.assert_not_called()


class SummarizerTests(unittest.TestCase):
    def test_go_gene_sets_use_fdr_and_direction(self) -> None:
        rows = [
            {"gene_id": "UP", "logFC": "1.2", "FDR": "0.01"},
            {"gene_id": "DOWN", "logFC": "-1.2", "FDR": "0.01"},
            {"gene_id": "NOT_FDR", "logFC": "2", "FDR": "0.2"},
        ]
        self.assertEqual(_go_gene_sets(rows, 0.05), {"up": ["UP"], "down": ["DOWN"]})

    def test_top_five_uses_internal_fdr_significant_logfc_from_one_cohort(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            analysis = root / "analysis"
            for cohort, rows in {
                "dev1": [["A", "2.0", "0.01"], ["B", "-4.0", "0.01"]],
                "dev2": [["C", "10.0", "0.2"]],
            }.items():
                path = analysis / "cohorts" / cohort / "edgeR"
                path.mkdir(parents=True)
                with (path / "edger_results.csv").open("w", newline="", encoding="utf-8") as handle:
                    writer = csv.writer(handle)
                    writer.writerow(["gene_id", "logFC", "FDR"])
                    writer.writerows(rows)
            report = {"fdr": 0.05, "candidate_ranking": [
                {"gene_id": "A", "discovery": "dev1", "passed": True},
                {"gene_id": "B", "discovery": "dev1", "passed": True},
                {"gene_id": "C", "discovery": "dev2", "passed": True},
            ]}
            (analysis / "validation").mkdir(parents=True)
            (analysis / "validation" / "validation_report.json").write_text(json.dumps(report), encoding="utf-8")
            cohort, genes, _ = _top_five(root)
            self.assertEqual(cohort, "dev1")
            self.assertEqual([gene["gene_id"] for gene in genes], ["B", "A"])


if __name__ == "__main__":
    unittest.main()

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.error import URLError

from rnahero.ontology import (
    ancestors,
    check_cohorts,
    cohort_ids,
    ground_assessments,
    ground_term,
    mapping_rate,
    swap_mismatched,
)

LUNG_DOCS = {"response": {"docs": [{"obo_id": "UBERON:0002048", "label": "lung", "exact_synonyms": ["pulmo"]}]}}
LUAD_DOCS = {"response": {"docs": [{"obo_id": "MONDO:0005061", "label": "lung adenocarcinoma", "exact_synonyms": ["LUAD"]}]}}
LUNG, LIVER, LEFT_LUNG = "UBERON:0002048", "UBERON:0002107", "UBERON:0008952"
LUAD, NSCLC = "MONDO:0005061", "MONDO:0005233"
ANCESTORS = {LEFT_LUNG: {LUNG}, LUAD: {NSCLC}}


def _assessment(tissue: str | None, disease: str | None) -> dict:
    return {"samples": [
        {"group": group, "included": True, "tissue": {"id": tissue}, "disease": {"id": disease if group == "case" else None}}
        for group in ("case", "case", "control", "control")
    ]}


class OlsLookupTests(unittest.TestCase):
    def setUp(self) -> None:
        cwd = os.getcwd()
        temporary = tempfile.TemporaryDirectory()
        os.chdir(temporary.name)
        self.addCleanup(temporary.cleanup)
        self.addCleanup(os.chdir, cwd)

    def test_ground_term_exact_match_cache_and_failures(self) -> None:
        with patch("rnahero.ontology._get_json", return_value=LUNG_DOCS) as get:
            self.assertEqual(ground_term("Lung", "uberon"), {"text": "Lung", "id": LUNG, "label": "lung", "status": "mapped"})
            self.assertEqual(ground_term("pulmo", "uberon")["id"], LUNG)
            self.assertEqual(ground_term("lung tissue", "uberon")["status"], "no_match")
            ground_term("LUNG", "uberon")
            self.assertEqual(get.call_count, 3)  # "LUNG" came from the cache
            self.assertTrue(Path(".rnahero/ontology_cache.json").is_file())
        with patch("rnahero.ontology._get_json", side_effect=URLError("down")) as get:
            self.assertEqual(ground_term("liver", "uberon")["status"], "ols_unavailable")
            self.assertEqual(ground_term("  ", "uberon")["status"], "no_term")
            self.assertEqual(ground_term(None, "mondo")["status"], "no_term")
            self.assertEqual(get.call_count, 1)

    def test_ancestors_and_assessment_grounding(self) -> None:
        with patch("rnahero.ontology._get_json", return_value={"_embedded": {"terms": [{"obo_id": NSCLC}, {"iri": "x"}]}}) as get:
            self.assertEqual(ancestors(LUAD, "mondo"), {NSCLC})
            self.assertIn("MONDO_0005061", get.call_args.args[0])
        with patch("rnahero.ontology._get_json", side_effect=TimeoutError):
            self.assertIsNone(ancestors(LIVER, "uberon"))
        studies = [{"cohort_assessment": {"samples": [
            {"group": "case", "tissue_term": "lung", "disease_term": "LUAD"},
            {"group": "control", "tissue_term": "lung", "disease_term": "LUAD"},
        ]}}]
        with patch("rnahero.ontology._get_json", side_effect=lambda url: LUNG_DOCS if "uberon" in url else LUAD_DOCS):
            ground_assessments(studies)
        case, control = studies[0]["cohort_assessment"]["samples"]
        self.assertEqual((case["tissue"]["id"], case["disease"]["id"]), (LUNG, LUAD))
        self.assertEqual(control["disease"]["status"], "no_term")


@patch("rnahero.ontology.ancestors", side_effect=lambda term_id, _ont: ANCESTORS.get(term_id, set()))
class CohortCheckTests(unittest.TestCase):
    def test_check_cohorts_rules(self, _anc) -> None:
        odd = [{"gse_id": f"G{i}", "tissue_id": tissue, "disease_id": LUAD} for i, tissue in enumerate([LUNG, LUNG, LEFT_LUNG, LIVER])]
        result = check_cohorts(odd, LUAD)
        self.assertEqual(result["tissue_reference"], LUNG)
        self.assertEqual(result["mismatched"], [{"gse_id": "G3", "reason": "tissue"}])  # LEFT_LUNG passes as a descendant
        self.assertEqual((result["tissue_consistent"], result["disease_consistent"]), (False, True))
        self.assertEqual(result["reason_codes"], ["ontology_mismatch"])

        tie = [{"gse_id": f"G{i}", "tissue_id": tissue, "disease_id": LUAD} for i, tissue in enumerate([LUNG, LUNG, LIVER, LIVER])]
        tied = check_cohorts(tie, LUAD)
        self.assertIsNone(tied["tissue_reference"])
        self.assertEqual((tied["mismatched"], tied["reason_codes"]), ([], ["ontology_mismatch"]))

        unmapped = [{"gse_id": "G0", "tissue_id": None, "disease_id": LUAD}, {"gse_id": "G1", "tissue_id": LUNG, "disease_id": LUAD}]
        self.assertEqual(check_cohorts(unmapped, None)["reason_codes"], ["ontology_unmapped"])

        broader = [{"gse_id": "G0", "tissue_id": LUNG, "disease_id": NSCLC}, {"gse_id": "G1", "tissue_id": LUNG, "disease_id": LUAD}]
        self.assertEqual(check_cohorts(broader, LUAD)["mismatched"], [{"gse_id": "G0", "reason": "disease"}])
        self.assertEqual(check_cohorts(broader, NSCLC)["mismatched"], [])

    def test_swap_cohort_ids_and_mapping_rate(self, _anc) -> None:
        studies = {gse: {"gse_id": gse, "cohort_assessment": _assessment(tissue, LUAD)} for gse, tissue in
                   [("D1", LUNG), ("D2", LUNG), ("D3", LUNG), ("E1", LIVER), ("S1", LIVER), ("S2", LUNG)]}
        selected = [{"gse_id": gse, "role": "development"} for gse in ("D1", "D2", "D3")] + [{"gse_id": "E1", "role": "external"}]
        new, swapped = swap_mismatched(selected, studies, list(studies.values()), LUAD)
        self.assertEqual(new[3]["gse_id"], "S2")
        self.assertEqual(swapped, [{"from": "E1", "to": "S2", "role": "external", "reason": "tissue"}])
        no_spare = {key: value for key, value in studies.items() if key != "S2"}
        self.assertEqual(swap_mismatched(selected, no_spare, list(no_spare.values()), LUAD), (selected, []))

        excluded = _assessment(LUNG, None)
        excluded["samples"].append({"group": "case", "included": False, "tissue": {"id": LIVER}, "disease": {"id": NSCLC}})
        self.assertEqual(cohort_ids(excluded), {"tissue_id": LUNG, "disease_id": None})
        self.assertEqual(mapping_rate([{"cohort_assessment": excluded}]), {"tissue": "4/4", "disease": "0/2"})


if __name__ == "__main__":
    unittest.main()

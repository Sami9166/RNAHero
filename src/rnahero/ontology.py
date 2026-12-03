"""Ground curator terms to UBERON/MONDO IDs via EBI OLS and check cohort comparability."""

from __future__ import annotations

import json
import ssl
from collections import Counter
from pathlib import Path
from typing import Any
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

import certifi

OLS_ROOT = "https://www.ebi.ac.uk/ols4/api"
OLS_TIMEOUT_SECONDS = 5
OBO_PREFIX = "http://purl.obolibrary.org/obo/"
CACHE_NAME = "ontology_cache.json"


def _get_json(url: str) -> dict[str, Any]:
    request = Request(url, headers={"Accept": "application/json", "User-Agent": "RNAHero/0.1"})
    with urlopen(request, timeout=OLS_TIMEOUT_SECONDS, context=ssl.create_default_context(cafile=certifi.where())) as response:
        return json.loads(response.read())


def _cache_path() -> Path:
    return Path.cwd() / ".rnahero" / CACHE_NAME


def _load_cache() -> dict[str, Any]:
    try:
        return json.loads(_cache_path().read_text(encoding="utf-8"))
    except (FileNotFoundError, json.JSONDecodeError):
        return {}


def _save_cache(cache: dict[str, Any]) -> None:
    path = _cache_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(cache, ensure_ascii=False, indent=2, sort_keys=True), encoding="utf-8")


def ground_term(text: str | None, ontology: str) -> dict[str, Any]:
    """Map a free-text term to an ontology ID, accepting only an exact label or exact synonym."""
    clean = " ".join(str(text or "").split())
    if not clean:
        return {"text": clean, "id": None, "label": None, "status": "no_term"}
    key = f"{ontology}:{clean.casefold()}"
    cache = _load_cache()
    if key in cache:
        return {"text": clean, **cache[key]}
    query = urlencode({"q": clean, "ontology": ontology, "exact": "true", "fieldList": "obo_id,label,exact_synonyms"})
    try:
        docs = _get_json(f"{OLS_ROOT}/search?{query}").get("response", {}).get("docs", [])
    except (OSError, ValueError):
        # Grounding is an extra check; an OLS outage must never stop the pipeline.
        return {"text": clean, "id": None, "label": None, "status": "ols_unavailable"}
    wanted = clean.casefold()
    match = next((
        doc for doc in docs
        if doc.get("obo_id") and wanted in {str(name).casefold() for name in [doc.get("label", ""), *doc.get("exact_synonyms", [])]}
    ), None)
    result = {"id": match["obo_id"], "label": match.get("label"), "status": "mapped"} if match else {"id": None, "label": None, "status": "no_match"}
    cache[key] = result
    _save_cache(cache)
    return {"text": clean, **result}


def ancestors(term_id: str, ontology: str) -> set[str] | None:
    """Return every hierarchical ancestor ID of a term, or None when OLS cannot be reached."""
    key = f"ancestors:{term_id}"
    cache = _load_cache()
    if key in cache:
        return set(cache[key])
    iri = quote(quote(OBO_PREFIX + term_id.replace(":", "_"), safe=""), safe="")
    try:
        terms = _get_json(f"{OLS_ROOT}/ontologies/{ontology}/terms/{iri}/hierarchicalAncestors?size=500").get("_embedded", {}).get("terms", [])
    except (OSError, ValueError):
        return None
    found = {str(term["obo_id"]) for term in terms if term.get("obo_id")}
    cache[key] = sorted(found)
    _save_cache(cache)
    return found


def ground_assessments(studies: list[dict[str, Any]]) -> None:
    """Attach `tissue` and `disease` grounding to every curator sample record in place."""
    for study in studies:
        for sample in study.get("cohort_assessment", {}).get("samples", []):
            sample["tissue"] = ground_term(sample.get("tissue_term"), "uberon")
            disease_term = sample.get("disease_term") if sample.get("group") == "case" else None
            sample["disease"] = ground_term(disease_term, "mondo")


def _majority(values: list[str]) -> str | None:
    ranked = Counter(values).most_common(2)
    if not ranked or (len(ranked) == 2 and ranked[0][1] == ranked[1][1]):
        return None
    return ranked[0][0]


def cohort_ids(assessment: dict[str, Any]) -> dict[str, str | None]:
    """Representative tissue (all included samples) and disease (included cases) IDs."""
    included = [sample for sample in assessment.get("samples", []) if sample.get("included")]
    tissues = [sample.get("tissue", {}).get("id") for sample in included]
    diseases = [sample.get("disease", {}).get("id") for sample in included if sample.get("group") == "case"]
    return {
        "tissue_id": _majority([item for item in tissues if item]),
        "disease_id": _majority([item for item in diseases if item]),
    }


def _related(term_id: str, reference: str, ontology: str) -> bool:
    if term_id == reference:
        return True
    return reference in (ancestors(term_id, ontology) or set()) or term_id in (ancestors(reference, ontology) or set())


def _descends(term_id: str, target: str) -> bool:
    return term_id == target or target in (ancestors(term_id, "mondo") or set())


def check_cohorts(cohorts: list[dict[str, Any]], target_disease_id: str | None) -> dict[str, Any]:
    """Compare cohort tissue IDs to their majority and disease IDs to the target disease."""
    reason_codes: set[str] = set()
    mismatched: list[dict[str, str]] = []
    tissue_ids = [str(cohort["tissue_id"]) for cohort in cohorts if cohort.get("tissue_id")]
    if len(tissue_ids) < len(cohorts):
        reason_codes.add("ontology_unmapped")
    reference = _majority(tissue_ids)
    if tissue_ids and reference is None:
        reason_codes.add("ontology_mismatch")
    for cohort in cohorts:
        if reference and cohort.get("tissue_id") and not _related(str(cohort["tissue_id"]), reference, "uberon"):
            mismatched.append({"gse_id": cohort["gse_id"], "reason": "tissue"})
    if not target_disease_id:
        reason_codes.add("ontology_unmapped")
    else:
        for cohort in cohorts:
            if not cohort.get("disease_id"):
                reason_codes.add("ontology_unmapped")
            elif cohort["gse_id"] not in {item["gse_id"] for item in mismatched} and not _descends(str(cohort["disease_id"]), target_disease_id):
                mismatched.append({"gse_id": cohort["gse_id"], "reason": "disease"})
    if mismatched:
        reason_codes.add("ontology_mismatch")
    return {
        "tissue_reference": reference,
        "tissue_consistent": bool(reference) and not any(item["reason"] == "tissue" for item in mismatched),
        "disease_consistent": bool(target_disease_id) and not any(item["reason"] == "disease" for item in mismatched),
        "mismatched": mismatched,
        "reason_codes": sorted(reason_codes),
    }


def _summary(study: dict[str, Any]) -> dict[str, Any]:
    return {"gse_id": study["gse_id"], **cohort_ids(study["cohort_assessment"])}


def swap_mismatched(
    selected: list[dict[str, Any]],
    studies_by_id: dict[str, dict[str, Any]],
    eligible: list[dict[str, Any]],
    target_disease_id: str | None,
) -> tuple[list[dict[str, Any]], list[dict[str, str]]]:
    """Replace each mismatched cohort with an unused eligible cohort that passes the same check."""
    cohorts = [_summary(studies_by_id[choice["gse_id"]]) for choice in selected]
    check = check_cohorts(cohorts, target_disease_id)
    reference = check["tissue_reference"]
    new_selected = [dict(choice) for choice in selected]
    used = {choice["gse_id"] for choice in selected}
    swapped: list[dict[str, str]] = []
    for item in check["mismatched"]:
        for study in eligible:
            if study["gse_id"] in used:
                continue
            ids = _summary(study)
            tissue_ok = ids["tissue_id"] is not None and reference is not None and _related(ids["tissue_id"], reference, "uberon")
            disease_ok = not target_disease_id or (ids["disease_id"] is not None and _descends(ids["disease_id"], target_disease_id))
            if tissue_ok and disease_ok:
                index = next(i for i, choice in enumerate(new_selected) if choice["gse_id"] == item["gse_id"])
                role = new_selected[index]["role"]
                new_selected[index] = {"gse_id": study["gse_id"], "role": role, "reason": f"ontology replacement for {item['gse_id']} ({item['reason']} mismatch)"}
                used.add(study["gse_id"])
                swapped.append({"from": item["gse_id"], "to": study["gse_id"], "role": role, "reason": item["reason"]})
                break
    return new_selected, swapped


def mapping_rate(studies: list[dict[str, Any]]) -> dict[str, str]:
    """Share of included samples with a mapped tissue ID, and of included cases with a disease ID."""
    included = [sample for study in studies for sample in study.get("cohort_assessment", {}).get("samples", []) if sample.get("included")]
    cases = [sample for sample in included if sample.get("group") == "case"]
    tissue = sum(1 for sample in included if sample.get("tissue", {}).get("id"))
    disease = sum(1 for sample in cases if sample.get("disease", {}).get("id"))
    return {"tissue": f"{tissue}/{len(included)}", "disease": f"{disease}/{len(cases)}"}

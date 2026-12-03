"""ADK agents used by RNAHero."""

from __future__ import annotations

import asyncio
import json
import os
import sys
from pathlib import Path
from typing import Any

from dotenv import load_dotenv


load_dotenv(Path(__file__).resolve().parents[2] / ".env")


INSTRUCTION = """You are RNAHero's study-selection orchestrator.
For a disease name in Korean or English, use the GEO MCP tools to find candidate bulk RNA-seq studies.
Call sample metadata before claiming case/control groups, bulk status, or subject independence.
Return evidence and uncertainty, never a clinical diagnosis. Select three development cohorts and one held-out cohort only when the metadata supports the comparison; otherwise report the missing condition.
Do not run edgeR, change a candidate list, or tune a cutoff from held-out external-cohort results."""

CRITIC_INSTRUCTION = """You are RNAHero's final read-only pipeline critic.
You receive a compact evidence packet assembled from the completed GEO/edgeR run. Critically assess both internal validation (the two development cohorts used after each discovery cohort) and external validation (the held-out cohort).

The packet includes a scope. When scope is "development", review only the named discovery cohort, ignore absent external validation, and use retry reason codes only for evidence that can be improved by replacing a development cohort. When scope is "final", assess the complete internal and held-out evidence.

Do not change candidates, directions, FDR, cutoffs, cohort roles, or acceptance criteria. Do not invent missing evidence. Treat candidate biomarkers as research candidates only; never make clinical-use claims.

The packet also carries "cohort_metadata_evidence": the Curator's own per-sample case/control evidence, exclusion codes, and group sizes for the cohort under review. Use it to judge metadata reliability and sample composition, and use "direction_discordant_count" plus each candidate's "direction_concordant" flag to judge cross-cohort expression-direction agreement. Report a group of fewer than three cases or three controls as a reproducibility limit.

Return JSON only with this exact shape:
{
  "verdict": "interpretable|caution|not_interpretable",
  "summary": "short Korean summary",
  "reason_codes": ["cohort_selection", "insufficient_internal_validation", "external_validation_gap", "reproducibility_gap", "no_locked_candidates", "id_mapping_gap"],
  "checks": [{"area":"cohort_selection|internal_validation|external_validation|reproducibility", "status":"pass|caution|fail", "evidence":"short Korean evidence"}],
  "strengths": ["..."],
  "concerns": ["..."],
  "next_steps": ["..."]
}
Use caution when evidence is incomplete, a metric is below the locked threshold, an external result is absent, or ID mapping/skipped candidates could affect interpretation."""

SUMMARIZER_INSTRUCTION = """You are RNAHero's final research summarizer.
You receive a completed deterministic biomarker summary: the internally selected top-five genes, internal and external validation metrics, PCA/heatmap artifact paths, and the critic report.
Do not re-rank genes, relax thresholds, or use external data to select a candidate. Treat every gene as a research candidate, never a clinical diagnostic.
The PCA and heatmap files have already been created. Do not call a tool during this task.
Return Korean Markdown only, beginning with "# RNAHero 요약 보고서". Include a concise conclusion, a table for the supplied five genes and their metrics, a visualization section citing the supplied PCA/heatmap PNG paths, a GO enrichment section when supplied (with its cohort-specific limitation and dot-plot path), the critic's concerns under "## 비판점", and a next step. Do not wrap the Markdown in a code fence."""


def _local_mcp_tools():
    from google.adk.tools.mcp_tool.mcp_session_manager import StdioConnectionParams
    from google.adk.tools.mcp_tool.mcp_toolset import McpToolset
    from mcp import StdioServerParameters

    return [McpToolset(connection_params=StdioConnectionParams(server_params=StdioServerParameters(
        command=sys.executable, args=["-m", "rnahero.geo_server"], cwd=str(Path(__file__).resolve().parents[2])
    )))]


def build_agent():
    """Create the GEO MCP orchestrator."""
    if not os.getenv("GEMINI_API_KEY"):
        raise RuntimeError("GEMINI_API_KEY is required to run the Gemini agent")
    from google.adk.agents import Agent

    return Agent(
        name="rnahero_orchestrator",
        model=os.getenv("GEMINI_MODEL", "gemini-3.5-flash-lite"),
        instruction=INSTRUCTION,
        tools=_local_mcp_tools(),
    )


def build_critic():
    """Create the final critic. It has no tools and cannot mutate the run."""
    if not os.getenv("GEMINI_API_KEY"):
        raise RuntimeError("GEMINI_API_KEY is required to run the Gemini agent")
    from google.adk.agents import Agent

    return Agent(
        name="pipeline_critic",
        model=os.getenv("GEMINI_MODEL", "gemini-3.5-flash-lite"),
        instruction=CRITIC_INSTRUCTION,
    )


def build_summarizer():
    """Create the ADK summarizer with access to the local visualization MCP tool."""
    if not os.getenv("GEMINI_API_KEY"):
        raise RuntimeError("GEMINI_API_KEY is required to run the Gemini agent")
    from google.adk.agents import Agent

    return Agent(
        name="rnahero_summarizer",
        model=os.getenv("GEMINI_MODEL", "gemini-3.5-flash-lite"),
        instruction=SUMMARIZER_INSTRUCTION,
        tools=_local_mcp_tools(),
    )


def _read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _analysis_artifact(output_dir: Path, filename: str) -> Path:
    current = output_dir / "analysis" / "validation" / filename
    legacy = output_dir / "analysis" / filename
    return current if current.is_file() else legacy if legacy.is_file() else output_dir / filename


def _provenance_artifact(output_dir: Path, filename: str) -> Path:
    current = output_dir / "provenance" / filename
    return current if current.is_file() else output_dir / filename


CRITIC_SAMPLE_LIMIT = 40


def _cohort_metadata_evidence(output_dir: Path, cohort_id: str) -> dict[str, Any]:
    """Give the critic the Curator's own case/control evidence for the cohort under review."""
    path = _provenance_artifact(output_dir, "curator_assessments.json")
    if not path.is_file():
        return {}
    study = next((item for item in _read_json(path) if str(item.get("gse_id")) == cohort_id), None)
    if not study:
        return {}
    assessment = study.get("cohort_assessment", {})
    samples = assessment.get("samples", [])
    return {
        "gse_id": cohort_id,
        "title": study.get("title", ""),
        "status": assessment.get("status"),
        "case_count": assessment.get("case_count"),
        "control_count": assessment.get("control_count"),
        "excluded_count": sum(1 for row in samples if not row.get("included")),
        "exclusion_reasons": sorted({str(code) for row in samples for code in row.get("excluded_by", [])}),
        "samples": [{key: row.get(key) for key in ("accession", "group", "included", "excluded_by", "evidence")} for row in samples[:CRITIC_SAMPLE_LIMIT]],
        "samples_truncated": len(samples) > CRITIC_SAMPLE_LIMIT,
    }


def _critic_packet(output_dir: Path, report: dict[str, Any]) -> dict[str, Any]:
    """Keep the ADK prompt small while preserving every decision-relevant metric."""
    ranking = report.get("candidate_ranking", [])
    locked = [row for row in ranking if row.get("passed")] or report.get("locked_candidates", [])
    cohorts_path = _provenance_artifact(output_dir, "cohorts.json")
    cohorts = _read_json(cohorts_path) if cohorts_path.is_file() else _read_json(_provenance_artifact(output_dir, "run_manifest.json")).get("cohorts", [])
    return {
        "cohorts": cohorts,
        "analysis_config": _read_json(_provenance_artifact(output_dir, "analysis_config.json")),
        "validation": {
            "thresholds": {key: report.get(key) for key in (
                "fdr", "min_validation_auc", "min_validation_sensitivity", "min_validation_specificity"
            )},
            "internal_validation_row_count": len(report.get("development_validation", [])),
            "ranked_candidate_count": len(ranking),
            "locked_candidates": locked,
            "top_ranked_candidates": ranking[:20],
            "external_validation": report.get("external_validation", []),
            "external_evaluated": report.get("external_evaluated", True),
            "skipped_candidate_count": len(report.get("skipped_candidates", [])),
            "gene_id_standardization": report.get("gene_id_standardization", {}),
        },
    }


def _scoped_critic_packet(output_dir: Path, scope: str, cohort_id: str | None = None) -> dict[str, Any]:
    """Limit development review to evidence from the named discovery cohort."""
    report = _read_json(_analysis_artifact(output_dir, "validation_report.json"))
    packet = _critic_packet(output_dir, report)
    packet["scope"] = scope
    if cohort_id:
        packet["cohort_id"] = cohort_id
        packet["cohort_metadata_evidence"] = _cohort_metadata_evidence(output_dir, cohort_id)
        validation = packet["validation"]
        for field in ("locked_candidates", "top_ranked_candidates"):
            validation[field] = [row for row in validation.get(field, []) if str(row.get("discovery")) == cohort_id]
        scoped_ranking = [row for row in report.get("candidate_ranking", []) if str(row.get("discovery")) == cohort_id]
        validation["ranked_candidate_count"] = len(scoped_ranking)
        validation["direction_discordant_count"] = sum(1 for row in scoped_ranking if not row.get("direction_concordant", True))
        validation["internal_validation_row_count"] = sum(1 for row in report.get("development_validation", []) if str(row.get("discovery")) == cohort_id)
        validation["skipped_candidate_count"] = sum(1 for row in report.get("skipped_candidates", []) if str(row.get("discovery")) == cohort_id)
    if scope == "development":
        packet["validation"]["external_validation"] = []
        packet["validation"]["external_evaluated"] = False
    return packet


async def _run_agent_async(agent: Any, app_name: str, prompt: str) -> str:
    from google.adk.runners import Runner
    from google.adk.sessions import InMemorySessionService
    from google.genai import types

    sessions = InMemorySessionService()
    session = await sessions.create_session(app_name=app_name, user_id="local")
    runner = Runner(agent=agent, app_name=app_name, session_service=sessions)
    responses: list[str] = []
    message = types.Content(role="user", parts=[types.Part(text=prompt)])
    async for event in runner.run_async(user_id="local", session_id=session.id, new_message=message):
        if event.is_final_response() and event.content:
            responses.extend(part.text for part in event.content.parts if part.text)
    if not responses:
        raise RuntimeError("ADK critic returned no final text")
    return "".join(responses)


async def _run_critic_async(prompt: str) -> str:
    return await _run_agent_async(build_critic(), "rnahero_critic", prompt)


def run_critic(output_dir: Path, *, scope: str = "final", cohort_id: str | None = None) -> dict[str, Any]:
    """Run one ADK critic turn against completed analysis artifacts."""
    packet = _scoped_critic_packet(output_dir, scope, cohort_id)
    prompt = "Completed RNAHero run evidence packet:\n" + json.dumps(packet, ensure_ascii=False)
    text = asyncio.run(_run_critic_async(prompt)).strip()
    if text.startswith("```"):
        text = text.split("\n", 1)[1].rsplit("```", 1)[0].strip()
    result = json.loads(text)
    if not isinstance(result, dict) or "verdict" not in result or "summary" not in result:
        raise RuntimeError("ADK critic did not return the required JSON report")
    reason_codes = result.get("reason_codes", [])
    if isinstance(reason_codes, str):
        reason_codes = [code.strip() for code in reason_codes.split(",") if code.strip()]
    elif not isinstance(reason_codes, list):
        reason_codes = []
    result["reason_codes"] = [str(code) for code in reason_codes]
    result["scope"] = scope
    if cohort_id:
        result["cohort_id"] = cohort_id
    result["engine"] = "google-adk"
    result["prompt"] = prompt
    return result


def run_development_critic(output_dir: Path, cohort_id: str) -> dict[str, Any]:
    """Critique one discovery cohort while keeping the held-out cohort read-only."""
    return run_critic(output_dir, scope="development", cohort_id=cohort_id)


def run_summarizer_agent(summary: dict[str, Any]) -> tuple[str, str]:
    """Ask the ADK summarizer to turn completed artifacts into a Markdown report."""
    prompt = "Completed deterministic summary packet:\n" + json.dumps(summary, ensure_ascii=False)
    text = asyncio.run(_run_agent_async(build_summarizer(), "rnahero_summarizer", prompt)).strip()
    if text.startswith("```"):
        text = text.split("\n", 1)[1].rsplit("```", 1)[0].strip()
    if not text.startswith("# RNAHero 요약 보고서"):
        raise RuntimeError("ADK summarizer did not return the required Markdown report")
    return text + "\n", prompt

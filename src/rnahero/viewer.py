"""Read-only browser view of a finished RNAHero run; it never starts an analysis."""

from __future__ import annotations

import html
import json
import re
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any


STATIC_DIR = Path(__file__).parent / "static"
PANELS = ("cohorts", "markers", "pca", "heatmap", "go", "critic", "report", "files")
# Only these three names are ever read out of STATIC_DIR, so no request path reaches the filesystem.
PAGES = {"/": "index.html", "/index.html": "index.html", "/style.css": "style.css", "/app.js": "app.js"}
MEDIA = {".html": "text/html; charset=utf-8", ".css": "text/css; charset=utf-8", ".js": "text/javascript; charset=utf-8",
         ".png": "image/png", ".csv": "text/csv; charset=utf-8", ".md": "text/markdown; charset=utf-8"}
DATA_FILES = ("analysis/biomarkers.csv", "analysis/candidate_scores.csv",
              "analysis/validation/internal_validation.csv", "analysis/validation/external_validation.csv",
              "report/summary_report.md")


def _read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else None


def _assets(output_dir: Path) -> dict[str, Path]:
    """Map every servable URL to a real file. A request path not in this map is a 404, never a lookup."""
    assets: dict[str, Path] = {}
    for cohort in sorted((output_dir / "report" / "figures").glob("*")):
        for name in ("top5_pca.png", "top5_heatmap.png"):
            if (cohort / name).is_file():
                assets[f"/asset/figure/{cohort.name}/{name}"] = cohort / name
    for cohort in sorted((output_dir / "analysis" / "go").glob("*")):
        if (cohort / "go_dotplot.png").is_file():
            assets[f"/asset/go/{cohort.name}/go_dotplot.png"] = cohort / "go_dotplot.png"
    for relative in DATA_FILES:
        if (output_dir / relative).is_file():
            assets["/asset/file/" + relative] = output_dir / relative
    return assets


def _markdown(text: str, output_dir: Path) -> str:
    """Render the subset the summarizer writes: headings, tables, lists, bold and code spans."""
    absolute = str(output_dir.resolve())
    lines = text.replace(absolute, output_dir.name).splitlines()
    out: list[str] = []
    table: list[str] = []
    listing = ""

    def inline(value: str) -> str:
        value = html.escape(value.strip())
        value = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", value)
        return re.sub(r"`(.+?)`", r"<code>\1</code>", value)

    def close_list() -> None:
        nonlocal listing
        if listing:
            out.append(f"</{listing}>")
            listing = ""

    def close_table() -> None:
        if not table:
            return
        cells = [[part.strip() for part in row.strip().strip("|").split("|")] for row in table]
        body = [row for row in cells[1:] if not all(set(cell) <= set(": -") for cell in row)]
        head = "".join(f"<th>{inline(cell)}</th>" for cell in cells[0])
        rows = "".join("<tr>" + "".join(f"<td>{inline(cell)}</td>" for cell in row) + "</tr>" for row in body)
        out.append(f"<table><thead><tr>{head}</tr></thead><tbody>{rows}</tbody></table>")
        table.clear()

    for line in lines:
        stripped = line.strip()
        if stripped.startswith("|"):
            close_list()
            table.append(stripped)
            continue
        close_table()
        if not stripped:
            close_list()
        elif stripped.startswith("## "):
            close_list()
            out.append(f"<h2>{inline(stripped[3:])}</h2>")
        elif stripped.startswith("# "):
            close_list()
            out.append(f"<h1>{inline(stripped[2:])}</h1>")
        elif stripped.startswith(("- ", "* ")):
            if listing != "ul":
                close_list()
                out.append("<ul>")
                listing = "ul"
            out.append(f"<li>{inline(stripped[2:])}</li>")
        elif re.match(r"^\d+\.\s", stripped):
            if listing != "ol":
                close_list()
                out.append("<ol>")
                listing = "ol"
            out.append(f"<li>{inline(re.sub(r'^\d+\.\s', '', stripped))}</li>")
        else:
            close_list()
            out.append(f"<p>{inline(stripped)}</p>")
    close_table()
    close_list()
    return "".join(out)


def _markers(manifest: dict[str, Any], external: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """One row per locked candidate: its internal validation cohorts plus the single held-out score."""
    external_auc = {row["gene_id"]: row for row in external or []}
    markers = []
    for gene in manifest.get("analysis", {}).get("top_biomarkers", []):
        points = [{"cohort": gene[f"validation_{index}_cohort"], "auc": gene[f"validation_{index}_auc"], "kind": "internal"}
                  for index in (1, 2) if gene.get(f"validation_{index}_cohort") and gene.get(f"validation_{index}_auc") is not None]
        held = external_auc.get(gene["gene_id"])
        if held:
            points.append({"cohort": held["cohort"], "auc": held["auc"], "kind": "external"})
        markers.append({
            "gene_id": gene["gene_id"],
            "discovery": gene.get("discovery", ""),
            "min_auc": gene["min_auc"],
            "points": points,
        })
    return markers


def _payload(output_dir: Path, show: list[str]) -> dict[str, Any]:
    manifest = _read_json(output_dir / "provenance" / "run_manifest.json")
    if not manifest:
        return {"stage": "empty", "output": str(output_dir)}
    if manifest.get("stage") != "complete":
        return {"stage": manifest.get("stage", "unknown"), "reason": manifest.get("reason"), "output": str(output_dir)}

    analysis = manifest.get("analysis", {})
    external = _read_json(output_dir / "analysis" / "validation" / "external_validation.json") or []
    assets = _assets(output_dir)
    roles = {cohort["gse_id"]: cohort.get("role", "") for cohort in manifest.get("cohorts", [])}
    report = output_dir / "report" / "summary_report.md"

    figures: dict[str, list[dict[str, str]]] = {"pca": [], "heatmap": [], "go": []}
    for url in assets:
        parts = url.split("/")
        cohort = parts[3] if len(parts) > 4 else ""
        if url.endswith("top5_pca.png"):
            figures["pca"].append({"cohort": cohort, "role": roles.get(cohort, ""), "url": url[1:]})
        elif url.endswith("top5_heatmap.png"):
            figures["heatmap"].append({"cohort": cohort, "role": roles.get(cohort, ""), "url": url[1:]})
        elif url.endswith("go_dotplot.png"):
            figures["go"].append({"cohort": cohort, "role": roles.get(cohort, ""), "url": url[1:]})
    for group in figures.values():
        group.sort(key=lambda item: item["role"] == "external")

    return {
        "stage": "complete",
        "disease": manifest.get("disease", ""),
        "created_at": manifest.get("created_at", ""),
        "output": str(output_dir),
        "show": show,
        "thresholds": {
            "fdr": analysis.get("fdr", 0.05),
            "auc": analysis.get("min_validation_auc", 0.8),
            "sensitivity": analysis.get("min_validation_sensitivity", 0.7),
            "specificity": analysis.get("min_validation_specificity", 0.7),
        },
        "counts": {
            "candidates": analysis.get("candidate_score_count", 0),
            "locked": analysis.get("biomarker_count", 0),
            "external": analysis.get("external_validation_count", 0),
        },
        "cohorts": manifest.get("cohorts", []),
        "markers": _markers(manifest, external),
        "critic": manifest.get("critic"),
        "figures": figures,
        "report_html": _markdown(report.read_text(encoding="utf-8"), output_dir) if report.is_file() else "",
        "files": [{"name": url.split("/asset/file/")[1], "url": url[1:], "bytes": path.stat().st_size}
                  for url, path in assets.items() if "/asset/file/" in url],
    }


class Handler(BaseHTTPRequestHandler):
    output_dir = Path("output")
    show: list[str] = list(PANELS)

    def _send(self, body: bytes, media: str) -> None:
        self.send_response(200)
        self.send_header("Content-Type", media)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self) -> None:
        path = self.path.split("?")[0]
        if path in PAGES:
            name = PAGES[path]
            self._send((STATIC_DIR / name).read_bytes(), MEDIA[Path(name).suffix])
            return
        if path == "/api/run":
            body = json.dumps(_payload(self.output_dir, self.show), ensure_ascii=False).encode()
            self._send(body, "application/json; charset=utf-8")
            return
        asset = _assets(self.output_dir).get(path)
        if asset is None:
            self.send_error(404, "not found")
            return
        self._send(asset.read_bytes(), MEDIA.get(asset.suffix, "application/octet-stream"))

    def log_message(self, _format: str, *_args: object) -> None:
        return


def serve(output_dir: Path, show: list[str] | None = None, port: int = 8000, open_browser: bool = True) -> None:
    """Serve one output directory until interrupted."""
    Handler.output_dir = output_dir
    Handler.show = list(show or PANELS)
    server = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    url = f"http://127.0.0.1:{port}"
    print(f"{output_dir} 결과를 {url} 에서 보고 있습니다. 종료하려면 Ctrl+C.")
    if open_browser:
        # A desktop-less machine has no browser to open; the printed URL is still the answer.
        threading.Timer(0.3, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        server.shutdown()


def find_runs(root: Path) -> list[dict[str, str]]:
    """Every directory under root that holds a run manifest, newest first."""
    runs = []
    for manifest in sorted(root.glob("*/provenance/run_manifest.json")) + sorted(root.glob("provenance/run_manifest.json")):
        data = _read_json(manifest) or {}
        runs.append({
            "output": str(manifest.parent.parent),
            "disease": data.get("disease", ""),
            "created_at": data.get("created_at", ""),
            "stage": data.get("stage", "unknown"),
        })
    return sorted(runs, key=lambda run: run["created_at"], reverse=True)

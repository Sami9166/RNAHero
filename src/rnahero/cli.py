"""Small command-line surface for the GEO retrieval and edgeR workflow."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from rnahero.agent import run_summarizer_agent
from rnahero.run import DEFAULT_MAX_LOOP_ROUNDS, fetch_geo_sample_metadata, fetch_raw_count_matrix, find_bulk_rnaseq, resume_analysis, run_disease
from rnahero.analysis import run_pipeline, run_summarizer
from rnahero.viewer import PANELS, find_runs, serve


def _panels(value: str) -> list[str]:
    chosen = [name.strip() for name in value.split(",") if name.strip()]
    unknown = [name for name in chosen if name not in PANELS]
    if unknown:
        raise argparse.ArgumentTypeError(f"unknown panel {', '.join(unknown)}; choose from {', '.join(PANELS)}")
    return chosen


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(prog="rnahero")
    commands = parser.add_subparsers(dest="command", required=True)
    search = commands.add_parser("search", help="find GEO RNA-seq studies with likely count matrices")
    search.add_argument("disease")
    search.add_argument("--organism", default="Homo sapiens")
    search.add_argument("--limit", type=int, default=4)
    metadata = commands.add_parser("metadata", help="get sample titles and characteristics")
    metadata.add_argument("gse_id")
    metadata.add_argument("--max-samples", type=int, default=200)
    download = commands.add_parser("download", help="download a verified raw-count candidate")
    download.add_argument("gse_id")
    download.add_argument("filename")
    download.add_argument("--output-dir", type=Path, default=Path("data/raw"))
    pipeline = commands.add_parser("pipeline", help="run 3 development cohorts and one held-out cohort")
    pipeline.add_argument("config", type=Path)
    run = commands.add_parser("run", help="search, save, select cohorts, and analyse in one command")
    run.add_argument("disease")
    run.add_argument("--output", type=Path, default=Path("output"))
    run.add_argument("--organism", default="Homo sapiens")
    run.add_argument("--limit", type=int, default=25)
    run.add_argument("--max-loop-rounds", type=int, default=DEFAULT_MAX_LOOP_ROUNDS, help="maximum bounded cohort-reselection rounds")
    run.add_argument("--show", type=_panels, default=list(PANELS), help=f"panels to open the viewer on: {', '.join(PANELS)}")
    run.add_argument("--port", type=int, default=8000)
    run.add_argument("--no-view", action="store_true", help="analyse only; do not open the viewer when it finishes")
    resume = commands.add_parser("resume", help="finish a retained analysis without repeating GEO collection or completed edgeR")
    resume.add_argument("--output", type=Path, default=Path("output"))
    summarize = commands.add_parser("summarize", help="write a top-logFC report and PCA/heatmap artifacts from a completed run")
    summarize.add_argument("--output", type=Path, default=Path("output"))
    view = commands.add_parser("view", help="read a finished run in the browser; runs no analysis")
    view.add_argument("output", type=Path, nargs="?", default=Path("output"))
    view.add_argument("--show", type=_panels, default=list(PANELS), help=f"panels to show: {', '.join(PANELS)}")
    view.add_argument("--port", type=int, default=8000)
    view.add_argument("--no-browser", action="store_true", help="print the address instead of opening a browser")
    view.add_argument("--list", action="store_true", help="list the runs under this directory and exit")

    args = parser.parse_args()
    if args.command == "search":
        result = find_bulk_rnaseq(args.disease, args.organism, args.limit)
    elif args.command == "metadata":
        result = fetch_geo_sample_metadata(args.gse_id, args.max_samples)
    elif args.command == "download":
        result = fetch_raw_count_matrix(args.gse_id, args.filename, args.output_dir)
    elif args.command == "pipeline":
        result = run_pipeline(args.config)
    elif args.command == "run":
        result = run_disease(args.disease, args.output, args.organism, args.limit, args.max_loop_rounds)
        print(json.dumps(result, ensure_ascii=False, indent=2))
        if not args.no_view:
            serve(args.output, args.show, args.port)
        return
    elif args.command == "resume":
        result = resume_analysis(args.output)
    elif args.command == "summarize":
        summary = run_summarizer(args.output)
        report_path = args.output / "report" / "summary_report.md"
        report_path.write_text(run_summarizer_agent(summary)[0], encoding="utf-8")
        result = {"report": str(report_path), "figures": summary["visualizations"]}
    else:
        if args.list:
            runs = find_runs(args.output)
            for run_info in runs:
                print(f"{run_info['output']}\t{run_info['stage']}\t{run_info['created_at'][:16]}\t{run_info['disease']}")
            if not runs:
                print(f"{args.output} 아래에 실행 기록이 없습니다.")
            return
        serve(args.output, args.show, args.port, not args.no_browser)
        return
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

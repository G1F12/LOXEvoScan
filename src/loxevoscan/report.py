"""Final report generation for LOXEvoScan."""

from __future__ import annotations

import html
from pathlib import Path


class ReportError(Exception):
    """Raised when a final report cannot be generated."""


def generate_final_report(
    results_dir: Path,
    output_dir: Path,
    output_format: str = "html",
) -> Path:
    """Create a compact index of reproducible LOXEvoScan result artifacts."""

    if output_format not in {"html", "md", "pdf"}:
        raise ReportError(f"Unsupported report format: {output_format}")
    output_dir.mkdir(parents=True, exist_ok=True)
    artifacts = sorted(
        path.relative_to(results_dir).as_posix()
        for path in results_dir.rglob("*")
        if path.is_file() and path.name != ".pipeline_state.json"
    )
    markdown = "\n".join(
        [
            "# LOXEvoScan Report",
            "",
            "Comparative molecular evolution analysis of lysyl oxidase.",
            "",
            "## Result Artifacts",
            *[f"- `{artifact}`" for artifact in artifacts],
            "",
        ]
    )
    if output_format == "md":
        output = output_dir / "LOXEvoScan_report.md"
        output.write_text(markdown, encoding="utf-8")
        return output
    if output_format == "pdf":
        raise ReportError("PDF output requires an external document renderer; use html or md")
    output = output_dir / "LOXEvoScan_report.html"
    items = "\n".join(f"<li><code>{html.escape(item)}</code></li>" for item in artifacts)
    output.write_text(
        "<!doctype html><html><head><meta charset=\"utf-8\">"
        "<title>LOXEvoScan Report</title></head><body>"
        "<h1>LOXEvoScan Report</h1>"
        "<p>Comparative molecular evolution analysis of lysyl oxidase.</p>"
        f"<h2>Result Artifacts</h2><ul>{items}</ul></body></html>\n",
        encoding="utf-8",
    )
    return output

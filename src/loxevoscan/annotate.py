"""Domain validation and annotation reporting for LOXEvoScan alignments."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from Bio import SeqIO

DOMAIN_SPECS = {
    "signal_peptide": {
        "title": "Signal Peptide",
        "range": "residues 1-21",
        "expected": 21,
        "tolerance": 5,
    },
    "propeptide": {
        "title": "Propeptide",
        "range": "residues 22-168",
        "expected": 147,
        "tolerance": 15,
    },
    "crl_domain": {
        "title": "CRL Domain",
        "range": "residues 169-250",
        "expected": 82,
        "tolerance": 15,
    },
    "catalytic_core": {
        "title": "Catalytic Core",
        "range": "residues 251-417",
        "expected": 167,
        "tolerance": 20,
    },
}


def _accession(record: Any) -> str:
    return str(record.description).split("|", 1)[0].split()[0]


def _segment_path(segments_dir: str | Path, domain_name: str) -> Path:
    return Path(segments_dir) / f"{domain_name}.fasta"


def _records(path: str | Path) -> list[Any]:
    return list(SeqIO.parse(str(path), "fasta"))


def _reference_length(path: str | Path, reference_accession: str) -> int:
    for record in _records(path):
        if _accession(record) == reference_accession:
            return sum(1 for residue in str(record.seq) if residue != "-")
    raise RuntimeError(f"Reference accession {reference_accession} not found in {path}")


def _validation_rows(segments_dir: str | Path, reference_accession: str) -> list[dict[str, Any]]:
    rows = []
    for domain_name, spec in DOMAIN_SPECS.items():
        actual = _reference_length(_segment_path(segments_dir, domain_name), reference_accession)
        expected = int(spec["expected"])
        tolerance = int(spec["tolerance"])
        passed = abs(actual - expected) <= tolerance
        rows.append(
            {
                "domain": domain_name,
                "title": spec["title"],
                "actual": actual,
                "expected": expected,
                "tolerance": tolerance,
                "passed": passed,
            }
        )
    return rows


def validate_domain_extraction(
    segments_dir: str | Path,
    reference_accession: str = "P28300",
) -> bool:
    """Validate extracted domain lengths against the human LOX reference."""

    rows = _validation_rows(segments_dir, reference_accession)
    for row in rows:
        status = "PASS" if row["passed"] else "FAIL"
        print(
            f"{status}: {row['title']} actual={row['actual']} "
            f"expected={row['expected']}±{row['tolerance']}"
        )
    return all(row["passed"] for row in rows)


def _segment_stats(path: str | Path) -> dict[str, Any]:
    records = _records(path)
    if not records:
        return {
            "n_sequences": 0,
            "alignment_length": 0,
            "mean_gap_fraction": 0.0,
            "fully_conserved_columns": 0,
        }

    sequences = [str(record.seq) for record in records]
    alignment_length = len(sequences[0])
    total_cells = len(sequences) * alignment_length
    gap_count = sum(sequence.count("-") for sequence in sequences)
    mean_gap_fraction = gap_count / total_cells if total_cells else 0.0

    conserved_columns = 0
    for column in range(alignment_length):
        residues = [sequence[column] for sequence in sequences]
        if "-" not in residues and len(set(residues)) == 1:
            conserved_columns += 1

    return {
        "n_sequences": len(records),
        "alignment_length": alignment_length,
        "mean_gap_fraction": mean_gap_fraction,
        "fully_conserved_columns": conserved_columns,
    }


def annotate_alignment_report(segments_dir: str | Path, output_path: str | Path) -> None:
    """Write a Markdown annotation report for extracted alignment segments."""

    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)

    lines = ["# LOXEvoScan Alignment Annotation Report", ""]
    for domain_name, spec in DOMAIN_SPECS.items():
        stats = _segment_stats(_segment_path(segments_dir, domain_name))
        lines.extend(
            [
                f"## {spec['title']} ({spec['range']})",
                f"- Sequences: {stats['n_sequences']}",
                f"- Alignment columns: {stats['alignment_length']}",
                f"- Mean gap fraction: {stats['mean_gap_fraction']:.2f}",
                f"- Fully conserved columns: {stats['fully_conserved_columns']}",
                "",
            ]
        )

    validation_rows = _validation_rows(segments_dir, "P28300")
    lines.extend(
        [
            "## Domain Extraction Validation",
            "| Domain | Status | Actual reference residues | Expected | Tolerance |",
            "| --- | --- | ---: | ---: | ---: |",
        ]
    )
    for row in validation_rows:
        status = "PASS" if row["passed"] else "FAIL"
        lines.append(
            f"| {row['title']} | {status} | {row['actual']} | "
            f"{row['expected']} | ±{row['tolerance']} |"
        )
    lines.extend(
        [
            "",
            "## Interpretation",
            "Expected pattern: catalytic_core should show highest conservation",
            "(lowest mean gap fraction, most conserved columns).",
            "If propeptide or CRL show higher conservation than catalytic core,",
            "re-check alignment parameters.",
            "",
        ]
    )
    output.write_text("\n".join(lines), encoding="utf-8")

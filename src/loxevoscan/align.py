"""Multiple sequence alignment and domain extraction for LOXEvoScan."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any

import yaml
from Bio import SeqIO


def _records_from_fasta(path: str | Path) -> list[Any]:
    return list(SeqIO.parse(str(path), "fasta"))


def _accession(record: Any) -> str:
    return str(record.description).split("|", 1)[0].split()[0]


def _write_records(records: list[tuple[str, str]], output_fasta: str | Path) -> None:
    output_path = Path(output_fasta)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            for start in range(0, len(sequence), 60):
                handle.write(f"{sequence[start:start + 60]}\n")


def _ensure_reference_header(
    alignment_fasta: str | Path,
    reference_accession: str = "P28300",
) -> None:
    records = _records_from_fasta(alignment_fasta)
    if any(_accession(record) == reference_accession for record in records):
        return

    normalized: list[tuple[str, str]] = []
    reference_assigned = False
    for record in records:
        header = record.description
        sequence = str(record.seq)
        ungapped_length = len(sequence.replace("-", ""))
        if (
            not reference_assigned
            and "|Homo sapiens|" in header
            and ungapped_length == 417
        ):
            parts = header.split("|")
            if len(parts) >= 4:
                parts[0] = reference_accession
                header = "|".join(parts)
                reference_assigned = True
        normalized.append((header, sequence))

    if not reference_assigned:
        raise RuntimeError(
            f"Reference accession {reference_accession} not found in {alignment_fasta}"
        )

    _write_records(normalized, alignment_fasta)


def run_mafft(input_fasta: str | Path, output_fasta: str | Path, threads: int = 4) -> None:
    """Run MAFFT and write a full multiple sequence alignment."""

    input_path = Path(input_fasta)
    output_path = Path(output_fasta)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    logs_dir = Path("logs")
    logs_dir.mkdir(parents=True, exist_ok=True)
    log_path = logs_dir / "mafft.log"

    command = ["mafft", "--auto", "--thread", str(threads), str(input_path)]
    with output_path.open("w", encoding="utf-8", newline="\n") as stdout_handle:
        result = subprocess.run(
            command,
            stdout=stdout_handle,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )

    log_path.write_text(result.stderr or "", encoding="utf-8")
    if result.returncode != 0:
        raise RuntimeError(f"MAFFT failed with return code {result.returncode}. See {log_path}")

    n_sequences = sum(1 for _ in SeqIO.parse(str(output_path), "fasta"))
    print(f"MAFFT alignment complete: {n_sequences} sequences aligned")


def qc_alignment(
    input_fasta: str | Path,
    output_fasta: str | Path,
    max_gap_fraction: float = 0.30,
) -> dict[str, Any]:
    """Filter aligned sequences by gap fraction while preserving the reference."""

    records = _records_from_fasta(input_fasta)
    if not records:
        raise RuntimeError(f"No alignment records found in {input_fasta}")

    alignment_length = len(str(records[0].seq))
    passing: list[tuple[str, str]] = []
    rejected_ids: list[str] = []

    for record in records:
        sequence = str(record.seq)
        accession = _accession(record)
        gap_fraction = sequence.count("-") / alignment_length if alignment_length else 0.0
        if accession == "P28300" or gap_fraction <= max_gap_fraction:
            passing.append((record.description, sequence))
        else:
            rejected_ids.append(accession)

    _write_records(passing, output_fasta)

    result = {
        "total_input": len(records),
        "passed": len(passing),
        "rejected": len(rejected_ids),
        "rejected_ids": rejected_ids,
        "alignment_length": alignment_length,
    }
    print(
        f"QC complete: {result['passed']}/{result['total_input']} sequences passed "
        f"(gap threshold: {max_gap_fraction})"
    )

    if result["passed"] < 8:
        raise RuntimeError(f"Too few sequences passed QC: {result['passed']}")

    return result


def find_reference_position(
    alignment_fasta: str | Path,
    reference_accession: str = "P28300",
) -> dict[int, int]:
    """Map reference residue positions to alignment columns."""

    for record in _records_from_fasta(alignment_fasta):
        if _accession(record) != reference_accession:
            continue
        mapping: dict[int, int] = {}
        residue_position = 0
        for alignment_column, residue in enumerate(str(record.seq), start=1):
            if residue == "-":
                continue
            residue_position += 1
            mapping[residue_position] = alignment_column
        return mapping

    raise RuntimeError(f"Reference accession {reference_accession} not found in {alignment_fasta}")


def extract_domain_segment(
    alignment_fasta: str | Path,
    domain_name: str,
    ref_start: int,
    ref_end: int,
    position_map: dict[int, int],
    output_fasta: str | Path,
) -> int:
    """Extract a reference-coordinate domain segment from an alignment."""

    if ref_start not in position_map or ref_end not in position_map:
        raise RuntimeError(f"Reference range {ref_start}-{ref_end} missing from position map")

    start_col = position_map[ref_start] - 1
    end_col = position_map[ref_end]
    records = _records_from_fasta(alignment_fasta)
    sliced = [(record.description, str(record.seq)[start_col:end_col]) for record in records]

    keep_columns = [
        index
        for index in range(len(sliced[0][1]))
        if any(sequence[index] != "-" for _, sequence in sliced)
    ]
    cleaned = [
        (header, "".join(sequence[index] for index in keep_columns))
        for header, sequence in sliced
    ]

    _write_records(cleaned, output_fasta)
    n_cols = len(keep_columns)
    print(
        f"Extracted {domain_name}: {n_cols} alignment columns "
        f"(reference residues {ref_start}-{ref_end})"
    )
    return n_cols


def run_alignment_pipeline(config_path: str = "configs/dataset.yaml") -> None:
    """Run MAFFT, QC filtering, reference mapping, and domain extraction."""

    config = yaml.safe_load(Path(config_path).read_text(encoding="utf-8"))
    aligned_dir = Path("data/aligned")
    segments_dir = aligned_dir / "segments"
    results_dir = Path("results")
    for directory in (aligned_dir, segments_dir, results_dir, Path("logs")):
        directory.mkdir(parents=True, exist_ok=True)

    input_fasta = Path("data/sequences/lox_sequences_annotated.fasta")
    full_msa = aligned_dir / "lox_msa_full.fasta"
    qc_msa = aligned_dir / "lox_msa_qc.fasta"

    run_mafft(input_fasta, full_msa)
    qc_result = qc_alignment(full_msa, qc_msa)
    _ensure_reference_header(qc_msa)
    position_map = find_reference_position(qc_msa)

    segments: dict[str, dict[str, Any]] = {}
    for domain_name, bounds in config["reference"]["domains"].items():
        ref_start, ref_end = int(bounds[0]), int(bounds[1])
        output_fasta = segments_dir / f"{domain_name}.fasta"
        n_cols = extract_domain_segment(
            qc_msa,
            domain_name,
            ref_start,
            ref_end,
            position_map,
            output_fasta,
        )
        segments[domain_name] = {
            "ref_range": [ref_start, ref_end],
            "alignment_cols": n_cols,
        }

    summary = {
        "total_sequences": qc_result["total_input"],
        "qc_passed": qc_result["passed"],
        "qc_rejected": qc_result["rejected"],
        "alignment_length": qc_result["alignment_length"],
        "segments": segments,
    }
    summary_path = results_dir / "alignment_summary.json"
    summary_text = json.dumps(summary, indent=2)
    summary_path.write_text(summary_text + "\n", encoding="utf-8")

    print("Pipeline complete. Segments written to data/aligned/segments/")
    print(summary_text)

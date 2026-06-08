"""Molecular selection analyses for LOXEvoScan."""

from __future__ import annotations

import json
import logging
import re
import shutil
import subprocess
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq

logger = logging.getLogger(__name__)

HYPHY_TIMEOUT = 3600


class SelectionError(Exception):
    """Raised when a selection analysis cannot be completed."""


@dataclass
class SelectionResults:
    """Results produced by the four HyPhy selection analyses."""

    busted: dict[str, Any]
    absrel: dict[str, Any]
    fubar: dict[str, Any]
    fel: dict[str, Any]
    summary: dict[str, Any]
    timestamp: str


def _selection_dir(output_dir: Path) -> Path:
    directory = output_dir if output_dir.name == "selection" else output_dir / "selection"
    directory.mkdir(parents=True, exist_ok=True)
    return directory


def _record_keys(record: Any) -> set[str]:
    description = str(record.description)
    first = description.split()[0]
    return {str(record.id), first, first.split("|", 1)[0]}


def prepare_codon_alignment(
    protein_fasta: Path,
    cds_fasta: Path,
    output_dir: Path,
) -> Path:
    """Back-translate a protein alignment using corresponding coding sequences."""

    destination = _selection_dir(output_dir) / "codon_aligned.fasta"
    proteins = list(SeqIO.parse(str(protein_fasta), "fasta"))
    coding_records = list(SeqIO.parse(str(cds_fasta), "fasta"))
    if not proteins:
        raise SelectionError(f"No protein sequences found in {protein_fasta}")
    if not coding_records:
        raise SelectionError(f"No CDS sequences found in {cds_fasta}")

    cds_by_key: dict[str, Any] = {}
    for record in coding_records:
        for key in _record_keys(record):
            cds_by_key[key] = record

    accepted: list[tuple[str, str]] = []
    for protein in proteins:
        cds_record = next(
            (cds_by_key[key] for key in _record_keys(protein) if key in cds_by_key),
            None,
        )
        if cds_record is None:
            logger.warning("Skipping %s: matching CDS not found", protein.id)
            continue

        cds = str(cds_record.seq).upper().replace("-", "").replace("U", "T")
        if len(cds) % 3:
            logger.warning("Skipping %s: CDS length is not divisible by three", protein.id)
            continue

        codons = [cds[index : index + 3] for index in range(0, len(cds), 3)]
        translated = str(Seq(cds).translate())
        if translated.endswith("*"):
            translated = translated[:-1]
            codons = codons[:-1]
        if "*" in translated:
            logger.warning("Skipping %s: CDS contains a premature stop codon", protein.id)
            continue

        aligned_protein = str(protein.seq).upper()
        ungapped = aligned_protein.replace("-", "").replace(".", "")
        if len(ungapped) != len(codons):
            logger.warning(
                "Skipping %s: protein has %d residues but CDS encodes %d",
                protein.id,
                len(ungapped),
                len(codons),
            )
            continue

        mismatch = any(
            expected not in {"X", translated_residue}
            and translated_residue != "X"
            for expected, translated_residue in zip(ungapped, translated)
        )
        if mismatch:
            logger.warning("Skipping %s: CDS translation does not match protein", protein.id)
            continue

        codon_index = 0
        aligned_codons: list[str] = []
        for residue in aligned_protein:
            if residue in {"-", "."}:
                aligned_codons.append("---")
            else:
                aligned_codons.append(codons[codon_index])
                codon_index += 1
        accepted.append((protein.description, "".join(aligned_codons)))

    if not accepted:
        raise SelectionError("No valid protein/CDS pairs remained after codon validation")

    with destination.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in accepted:
            handle.write(f">{header}\n")
            for index in range(0, len(sequence), 60):
                handle.write(sequence[index : index + 60] + "\n")
    logger.info("Wrote %d codon-aligned sequences to %s", len(accepted), destination)
    return destination


def _require_hyphy() -> str:
    executable = shutil.which("hyphy")
    if executable is None:
        raise SelectionError(
            "HyPhy executable 'hyphy' was not found in PATH. Install HyPhy "
            "(https://github.com/veg/hyphy) and add its binary directory to PATH."
        )
    return executable


def _run_hyphy(
    analysis: str,
    codon_fasta: Path,
    tree_file: Path,
    output_dir: Path,
) -> Path:
    executable = _require_hyphy()
    output_json = output_dir / f"{analysis}_result.json"
    log_file = output_dir / f"{analysis}.log"
    command = [
        executable,
        analysis,
        "--alignment",
        str(codon_fasta),
        "--tree",
        str(tree_file),
        "--output",
        str(output_json),
    ]
    try:
        completed = subprocess.run(
            command,
            capture_output=True,
            text=True,
            check=False,
            timeout=HYPHY_TIMEOUT,
        )
    except subprocess.TimeoutExpired as exc:
        raise SelectionError(f"HyPhy {analysis} timed out after {HYPHY_TIMEOUT}s") from exc
    except OSError as exc:
        raise SelectionError(f"Could not start HyPhy {analysis}: {exc}") from exc

    log_file.write_text(
        f"$ {' '.join(command)}\n\nSTDOUT:\n{completed.stdout or ''}"
        f"\nSTDERR:\n{completed.stderr or ''}",
        encoding="utf-8",
    )
    if completed.returncode != 0:
        raise SelectionError(
            f"HyPhy {analysis} failed with exit code {completed.returncode}; see {log_file}"
        )
    if not output_json.exists():
        raise SelectionError(f"HyPhy {analysis} did not create {output_json}")
    return output_json


def _load_json(path: Path, analysis: str) -> dict[str, Any]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise SelectionError(f"Could not parse HyPhy {analysis} output {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise SelectionError(f"HyPhy {analysis} output is not a JSON object: {path}")
    return data


def _number(value: Any, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _rate_distribution(model: dict[str, Any]) -> list[Any]:
    rates = model.get("Rate Distributions", model.get("rate distributions", []))
    if isinstance(rates, dict):
        for value in rates.values():
            if isinstance(value, list):
                return value
        return []
    return rates if isinstance(rates, list) else []


def _parse_busted(path: Path) -> dict[str, Any]:
    data = _load_json(path, "BUSTED")
    test = data.get("test results", {})
    fits = data.get("fits", {})
    unconstrained = fits.get("Unconstrained model", fits.get("Unconstrained", {}))
    distribution = _rate_distribution(unconstrained)

    omega3: float | None = None
    positive_proportion = 0.0
    for item in distribution:
        if isinstance(item, (list, tuple)) and len(item) >= 2:
            omega, proportion = _number(item[0]), _number(item[1])
        elif isinstance(item, dict):
            omega = _number(item.get("omega", item.get("rate")))
            proportion = _number(item.get("proportion", item.get("weight")))
        else:
            continue
        if omega > 1 and (omega3 is None or omega > omega3):
            omega3 = omega
            positive_proportion += proportion

    return {
        "p_value": _number(test.get("p-value", test.get("p value")), 1.0),
        "LRT": _number(test.get("LRT")),
        "omega3": omega3,
        "positive_site_proportion": positive_proportion,
        "rate_distribution": distribution,
        "result_file": str(path),
    }


def _holm_adjust(p_values: list[float]) -> list[float]:
    count = len(p_values)
    order = sorted(range(count), key=p_values.__getitem__)
    adjusted = [1.0] * count
    running = 0.0
    for rank, index in enumerate(order):
        candidate = min(1.0, (count - rank) * p_values[index])
        running = max(running, candidate)
        adjusted[index] = running
    return adjusted


def _parse_absrel(path: Path) -> dict[str, Any]:
    data = _load_json(path, "aBSREL")
    attributes = data.get("branch attributes", {})
    branch_block = next(
        (value for value in attributes.values() if isinstance(value, dict)),
        attributes if isinstance(attributes, dict) else {},
    )
    rows: list[tuple[str, dict[str, Any], float, bool]] = []
    for branch, values in branch_block.items():
        if not isinstance(values, dict):
            continue
        corrected = values.get("Corrected P-value")
        raw = values.get("p-value", values.get("P-value", corrected))
        rows.append((str(branch), values, _number(raw, 1.0), corrected is not None))

    raw_to_adjust = [row[2] for row in rows]
    adjusted = _holm_adjust(raw_to_adjust)
    results: dict[str, Any] = {}
    for index, (branch, values, _, has_corrected) in enumerate(rows):
        p_value = (
            _number(values.get("Corrected P-value"), 1.0)
            if has_corrected
            else adjusted[index]
        )
        if p_value < 0.05:
            results[branch] = {
                "p_value": p_value,
                "LRT": _number(values.get("LRT")),
                "omega_distribution": values.get(
                    "Rate Distributions", values.get("Rate distribution", [])
                ),
            }
    return results


def _mask_contains(domain_mask: np.ndarray, codon: int) -> bool:
    mask = np.asarray(domain_mask)
    if mask.ndim != 1 or codon < 1 or codon > len(mask):
        return False
    return bool(mask[codon - 1])


def _parse_fubar(path: Path, domain_mask: np.ndarray) -> dict[str, Any]:
    data = _load_json(path, "FUBAR")
    rows = data.get("analysis results", [])
    positive: list[dict[str, Any]] = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        codon = int(_number(row.get("codon", row.get("Codon")), -1))
        posterior = _number(
            row.get("Prob[alpha<beta]", row.get("posterior probability")),
        )
        if posterior > 0.9 and _mask_contains(domain_mask, codon):
            positive.append(
                {
                    "codon": codon,
                    "alpha": _number(row.get("alpha")),
                    "beta": _number(row.get("beta")),
                    "posterior_probability": posterior,
                    "bayes_factor": _number(row.get("BayesFactor[alpha<beta]")),
                    "near_bmp1_cleavage": abs(codon - 168) <= 5,
                }
            )
    return {
        "positive_sites": positive,
        "near_bmp1_sites": [site for site in positive if site["near_bmp1_cleavage"]],
        "result_file": str(path),
    }


def _parse_fel(path: Path, domain_mask: np.ndarray) -> dict[str, Any]:
    data = _load_json(path, "FEL")
    rows = data.get("content", {}).get("body", data.get("analysis results", []))
    discovery: list[dict[str, Any]] = []
    strict: list[dict[str, Any]] = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        codon = int(_number(row.get("Codon", row.get("codon")), -1))
        p_value = _number(row.get("p-value", row.get("P-value")), 1.0)
        alpha = _number(row.get("dS", row.get("alpha")))
        beta = _number(row.get("dN", row.get("beta")))
        positive_class = str(row.get("class", "")).lower() == "positive" or beta > alpha
        if p_value < 0.1 and positive_class and _mask_contains(domain_mask, codon):
            site = {
                "codon": codon,
                "dS": alpha,
                "dN": beta,
                "dN_dS": beta / alpha if alpha else None,
                "p_value": p_value,
                "LRT": _number(row.get("LRT")),
            }
            discovery.append(site)
            if p_value < 0.05:
                strict.append(site)
    return {
        "positive_sites": discovery,
        "strict_positive_sites": strict,
        "result_file": str(path),
    }


def _label_foreground_tree(
    tree_file: Path,
    foreground_branches: list[str],
    output_dir: Path,
) -> Path:
    tree = tree_file.read_text(encoding="utf-8").strip()
    matched: list[str] = []
    for branch in foreground_branches:
        pattern = rf"(?<=[(,])({re.escape(branch)})(?=[:),])"
        tree, count = re.subn(pattern, r"\1{Foreground}", tree)
        if count:
            matched.append(branch)
    if foreground_branches and not matched:
        raise SelectionError("None of the requested foreground branches occur in the tree")
    destination = output_dir / "foreground.tree"
    destination.write_text(tree + "\n", encoding="utf-8")
    return destination


def run_busted(
    codon_fasta: Path,
    tree_file: Path,
    foreground_branches: list[str],
    output_dir: Path,
) -> dict[str, Any]:
    """Run BUSTED on branches labeled as the foreground set."""

    directory = _selection_dir(output_dir)
    labeled_tree = _label_foreground_tree(tree_file, foreground_branches, directory)
    config = {
        "analysis": "BUSTED",
        "alignment": str(codon_fasta),
        "tree": str(labeled_tree),
        "branches": "Foreground",
        "foreground_branches": foreground_branches,
    }
    (directory / "busted_config.json").write_text(
        json.dumps(config, indent=2) + "\n", encoding="utf-8"
    )
    executable = _require_hyphy()
    output_json = directory / "busted_result.json"
    log_file = directory / "busted.log"
    command = [
        executable,
        "busted",
        "--alignment",
        str(codon_fasta),
        "--tree",
        str(labeled_tree),
        "--branches",
        "Foreground",
        "--output",
        str(output_json),
    ]
    try:
        completed = subprocess.run(
            command,
            capture_output=True,
            text=True,
            check=False,
            timeout=HYPHY_TIMEOUT,
        )
    except subprocess.TimeoutExpired as exc:
        raise SelectionError(f"HyPhy BUSTED timed out after {HYPHY_TIMEOUT}s") from exc
    except OSError as exc:
        raise SelectionError(f"Could not start HyPhy BUSTED: {exc}") from exc
    log_file.write_text(
        f"$ {' '.join(command)}\n\nSTDOUT:\n{completed.stdout or ''}"
        f"\nSTDERR:\n{completed.stderr or ''}",
        encoding="utf-8",
    )
    if completed.returncode != 0:
        raise SelectionError(
            f"HyPhy BUSTED failed with exit code {completed.returncode}; see {log_file}"
        )
    if not output_json.exists():
        raise SelectionError(f"HyPhy BUSTED did not create {output_json}")
    return _parse_busted(output_json)


def run_absrel(codon_fasta: Path, tree_file: Path, output_dir: Path) -> dict[str, Any]:
    """Run aBSREL and return branches significant after Holm correction."""

    directory = _selection_dir(output_dir)
    return _parse_absrel(_run_hyphy("absrel", codon_fasta, tree_file, directory))


def run_fubar(
    codon_fasta: Path,
    tree_file: Path,
    output_dir: Path,
    domain_mask: np.ndarray,
) -> dict[str, Any]:
    """Run FUBAR and retain positively selected sites inside the domain mask."""

    directory = _selection_dir(output_dir)
    return _parse_fubar(
        _run_hyphy("fubar", codon_fasta, tree_file, directory), domain_mask
    )


def run_fel(
    codon_fasta: Path,
    tree_file: Path,
    output_dir: Path,
    domain_mask: np.ndarray,
) -> dict[str, Any]:
    """Run FEL and retain positively selected sites inside the domain mask."""

    directory = _selection_dir(output_dir)
    return _parse_fel(_run_hyphy("fel", codon_fasta, tree_file, directory), domain_mask)


def _domain_mask(length: int, bounds: tuple[int, int]) -> np.ndarray:
    mask = np.zeros(length, dtype=bool)
    start, end = int(bounds[0]), int(bounds[1])
    mask[max(0, start - 1) : min(length, end)] = True
    return mask


def _metadata_category(metadata: dict[str, Any]) -> str:
    return str(metadata.get("category", metadata.get("group", ""))).lower()


def _foreground_names(species_metadata: dict[str, Any]) -> list[str]:
    names: list[str] = []
    for accession, metadata in species_metadata.items():
        if not isinstance(metadata, dict) or _metadata_category(metadata) != "high_load":
            continue
        names.extend(
            str(value)
            for value in (accession, metadata.get("organism"), metadata.get("species"))
            if value
        )
    return list(dict.fromkeys(names))


def run_all_selection_analyses(
    aligned_fasta: Path,
    cds_fasta: Path,
    tree_file: Path,
    domain_annotations: dict[str, tuple[int, int]],
    species_metadata: dict[str, Any],
    output_dir: Path,
) -> SelectionResults:
    """Prepare a codon alignment and run BUSTED, aBSREL, FUBAR, and FEL."""

    directory = _selection_dir(output_dir)
    codon_fasta = prepare_codon_alignment(aligned_fasta, cds_fasta, directory)
    records = list(SeqIO.parse(str(codon_fasta), "fasta"))
    alignment_codons = len(records[0].seq) // 3
    propeptide = domain_annotations.get("propeptide", (22, 168))
    crl = domain_annotations.get(
        "crl_domain", domain_annotations.get("CRL", (169, 250))
    )
    foreground = _foreground_names(species_metadata)

    busted = run_busted(codon_fasta, tree_file, foreground, directory)
    absrel = run_absrel(codon_fasta, tree_file, directory)
    fubar = run_fubar(
        codon_fasta, tree_file, directory, _domain_mask(alignment_codons, propeptide)
    )
    fel = run_fel(
        codon_fasta, tree_file, directory, _domain_mask(alignment_codons, crl)
    )

    high_load_terms = {name.lower().replace(" ", "_") for name in foreground}
    significant_high_load = [
        branch
        for branch in absrel
        if branch.lower().replace(" ", "_") in high_load_terms
    ]
    results = SelectionResults(
        busted=busted,
        absrel=absrel,
        fubar=fubar,
        fel=fel,
        summary={"significant_high_load_branches": significant_high_load},
        timestamp=datetime.now(timezone.utc).isoformat(),
    )
    interpretation = interpret_results(results)
    results.summary.update(
        {
            "scenario": interpretation.split(":", 1)[0],
            "interpretation": interpretation,
        }
    )
    (directory / "selection_summary.json").write_text(
        json.dumps(asdict(results), indent=2) + "\n", encoding="utf-8"
    )
    return results


def interpret_results(results: SelectionResults) -> str:
    """Map combined selection signals to the project's three scenarios."""

    busted_significant = _number(results.busted.get("p_value"), 1.0) < 0.05
    near_cleavage = bool(
        results.fubar.get("near_bmp1_sites")
        or [
            site
            for site in results.fubar.get("positive_sites", [])
            if abs(int(site.get("codon", -1000)) - 168) <= 5
        ]
    )
    if busted_significant and near_cleavage:
        return "Scenario A: Positive selection in propeptide near BMP-1 cleavage"

    high_load = results.summary.get("significant_high_load_branches", [])
    fel_sites = results.fel.get(
        "positive_sites", results.fel.get("strict_positive_sites", [])
    )
    if high_load and fel_sites:
        return "Scenario B: Differential conservation in CRL collagen-binding interface"

    any_signal = (
        busted_significant
        or bool(results.absrel)
        or bool(results.fubar.get("positive_sites", []))
        or bool(fel_sites)
    )
    if not any_signal:
        return "Scenario C: Regulatory evolution hypothesis - publishable negative result"
    return "Mixed evidence: selection signals do not uniquely support Scenario A, B, or C"

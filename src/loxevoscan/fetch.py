"""Sequence retrieval and validation for LOXEvoScan."""

from __future__ import annotations

import logging
import re
import time
from pathlib import Path
from typing import Any
from urllib.parse import quote

import requests
import yaml
from Bio import Entrez, SeqIO

LOGGER = logging.getLogger(__name__)

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWYX")
PARALOGUE_MARKERS = (
    "LOXL1",
    "LOXL2",
    "LOXL3",
    "LOXL4",
    "lysyl oxidase-like",
    "lysyl oxidase like",
)


def _protein_name_from_uniprot(entry: dict[str, Any]) -> str:
    protein = entry.get("proteinDescription", {}) or {}
    recommended = protein.get("recommendedName", {}) or {}
    fullname = recommended.get("fullName", {}) or {}
    if value := fullname.get("value"):
        return value
    for alt in protein.get("alternativeNames", []) or []:
        alt_name = (alt.get("fullName") or {}).get("value")
        if alt_name:
            return alt_name
    return entry.get("uniProtkbId", "") or entry.get("primaryAccession", "")


def _normalise_sequence(seq: str) -> str:
    return re.sub(r"\s+", "", seq).upper()


def fetch_lox_ncbi(species_name: str, email: str, retmax: int = 5) -> list[dict[str, Any]]:
    """Query NCBI protein records for LOX sequences from a single species."""

    Entrez.email = email
    results: list[dict[str, Any]] = []
    try:
        search_handle = Entrez.esearch(
            db="protein",
            term=f"{species_name}[Organism] AND lysyl oxidase[Protein Name]",
            retmax=retmax,
        )
        search_record = Entrez.read(search_handle)
        search_handle.close()
        time.sleep(0.4)
        ids = search_record.get("IdList", [])
        for protein_id in ids:
            fetch_handle = Entrez.efetch(
                db="protein",
                id=protein_id,
                rettype="gb",
                retmode="text",
            )
            record = SeqIO.read(fetch_handle, "genbank")
            fetch_handle.close()
            sequence = _normalise_sequence(str(record.seq))
            accession = record.id.split(".")[0]
            results.append(
                {
                    "accession": accession,
                    "sequence": sequence,
                    "length": len(sequence),
                    "description": record.description,
                    "organism": record.annotations.get("organism", species_name),
                }
            )
            time.sleep(0.4)
    except Exception as exc:  # pragma: no cover - defensive network path
        LOGGER.warning("NCBI fetch failed for %s: %s", species_name, exc)
        return []
    return results


def fetch_lox_uniprot(species_name: str) -> list[dict[str, Any]]:
    """Query UniProt for LOX sequences from a single species."""

    encoded_species = quote(species_name)
    url = (
        "https://rest.uniprot.org/uniprotkb/search"
        f"?query=gene:LOX+organism_name:{encoded_species}&format=json&size=5"
    )
    try:
        response = requests.get(url, timeout=30)
        response.raise_for_status()
        payload = response.json()
    except Exception as exc:  # pragma: no cover - defensive network path
        LOGGER.warning("UniProt fetch failed for %s: %s", species_name, exc)
        return []

    results: list[dict[str, Any]] = []
    for entry in payload.get("results", []) or []:
        sequence = _normalise_sequence((entry.get("sequence") or {}).get("value", ""))
        accession = entry.get("primaryAccession", "")
        reviewed = entry.get("entryType") == "Swiss-Prot"
        results.append(
            {
                "accession": accession,
                "sequence": sequence,
                "length": len(sequence) or (entry.get("sequence") or {}).get("length", 0),
                "description": _protein_name_from_uniprot(entry),
                "organism": ((entry.get("organism") or {}).get("scientificName")) or species_name,
                "reviewed": reviewed,
            }
        )
    return results


def validate_sequence(seq_dict: dict[str, Any]) -> tuple[bool, str]:
    """Validate a candidate LOX sequence against project rules."""

    sequence = _normalise_sequence(str(seq_dict.get("sequence", "")))
    description = str(seq_dict.get("description", ""))
    length = int(seq_dict.get("length") or len(sequence))

    if length < 300 or length > 500:
        return False, "length_fail"

    description_lower = description.lower()
    if "lysyl oxidase" not in description_lower and "lox" not in description_lower:
        return False, "keyword_fail"

    if any(marker.lower() in description_lower for marker in PARALOGUE_MARKERS):
        return False, "paralogue_fail"

    if any(aa not in STANDARD_AA for aa in sequence):
        return False, "invalid_chars"

    return True, "ok"


def select_best_sequence(candidates: list[dict[str, Any]]) -> dict[str, Any] | None:
    """Choose the best validated LOX candidate for a species."""

    if not candidates:
        return None
    return min(
        candidates,
        key=lambda item: (
            not bool(item.get("reviewed", False)),
            abs(int(item.get("length", 0)) - 417),
            int(item.get("length", 0)),
            str(item.get("accession", "")),
        ),
    )


def build_fasta_header(seq_dict: dict[str, Any], biomech_category: str) -> str:
    """Build the FASTA header used by the LOXEvoScan dataset."""

    return (
        f">{seq_dict['accession']}|{seq_dict['organism']}|"
        f"{biomech_category}|len={seq_dict['length']}"
    )


def _write_fasta(records: list[tuple[str, str]], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in records:
            handle.write(f"{header}\n")
            for start in range(0, len(sequence), 60):
                handle.write(f"{sequence[start:start + 60]}\n")


def fetch_all_species(config_path: str = "configs/dataset.yaml") -> None:
    """Fetch, validate, and write LOX sequences for all configured species."""

    config = yaml.safe_load(Path(config_path).read_text(encoding="utf-8"))
    email = config["entrez"]["email"]
    retmax = int(config["entrez"].get("retmax", 5))
    output_dir = Path(config["output"]["sequences_dir"])
    fasta_path = output_dir / "lox_sequences_annotated.fasta"

    collected: list[dict[str, Any]] = []
    rejection_counts = {
        "length_fail": 0,
        "keyword_fail": 0,
        "paralogue_fail": 0,
        "invalid_chars": 0,
    }
    category_counts = {"high_load": 0, "medium_load": 0, "low_load": 0}

    for category, species_list in config["biomechanical_categories"].items():
        for species in species_list:
            ncbi_records = fetch_lox_ncbi(species, email, retmax=retmax)
            uniprot_records = fetch_lox_uniprot(species)
            combined = {
                record["accession"]: record
                for record in ncbi_records + uniprot_records
                if record.get("accession")
            }

            valid_candidates: list[dict[str, Any]] = []
            for record in combined.values():
                is_valid, reason = validate_sequence(record)
                if not is_valid:
                    rejection_counts[reason] += 1
                    continue
                valid_candidates.append(record)

            best = select_best_sequence(valid_candidates)
            if best is None:
                print(f"WARNING: No valid LOX found for {species}")
                continue

            ordered_valid = [
                best,
                *[candidate for candidate in valid_candidates if candidate is not best],
            ]
            for candidate in ordered_valid:
                record = dict(candidate)
                record["biomech_category"] = category
                collected.append(record)
            category_counts[category] += len(ordered_valid)

    records = [
        (build_fasta_header(record, record["biomech_category"]), record["sequence"])
        for record in collected
    ]
    _write_fasta(records, fasta_path)

    total = len(collected)
    rejected_total = sum(rejection_counts.values())
    print(f"Dataset complete: {total} sequences collected")
    print(
        "High load: {high} | Medium load: {medium} | Low load: {low}".format(
            high=category_counts["high_load"],
            medium=category_counts["medium_load"],
            low=category_counts["low_load"],
        )
    )
    print(
        "Rejected: {total} (length_fail: {length_fail}, keyword_fail: {keyword_fail}, "
        "paralogue_fail: {paralogue_fail}, invalid_chars: {invalid_chars})".format(
            total=rejected_total,
            **rejection_counts,
        )
    )

    if total < 10:
        raise RuntimeError(
            f"Insufficient data: only {total} sequences. Check API connectivity and species names."
        )

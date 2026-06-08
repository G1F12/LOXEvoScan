"""Structural mapping of evolutionary signals onto AlphaFold LOX models."""

from __future__ import annotations

import logging
import math
import re
import time
from pathlib import Path
from typing import Any

import numpy as np
import requests
from Bio.PDB import NeighborSearch, PDBParser

from .selection import SelectionResults

logger = logging.getLogger(__name__)

ALPHAFOLD_URL = "https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb"
SPECIES_NAMES = {
    "Q9TTS3": "horse",
    "A0A5F8BQI3": "kangaroo",
    "A0A337RZ37": "cheetah",
    "P28300": "human",
    "A0A2Y9PTV6": "bat",
    "A0A6P7TGC3": "sloth",
}


class StructureError(Exception):
    """Raised when structural mapping cannot be completed."""


def download_alphafold_structures(
    uniprot_ids: list[str],
    output_dir: Path,
) -> dict[str, Path | None]:
    """Download AlphaFold PDB models, retrying transient network failures."""

    output_dir.mkdir(parents=True, exist_ok=True)
    structures: dict[str, Path | None] = {}
    for uniprot_id in uniprot_ids:
        destination = output_dir / f"{uniprot_id}.pdb"
        if destination.exists() and destination.stat().st_size:
            structures[uniprot_id] = destination
            continue

        url = ALPHAFOLD_URL.format(uniprot_id=uniprot_id)
        for attempt in range(1, 4):
            try:
                response = requests.get(url, timeout=30)
                if response.status_code == 404:
                    logger.warning("No AlphaFold structure is available for %s", uniprot_id)
                    structures[uniprot_id] = None
                    break
                response.raise_for_status()
                destination.write_bytes(response.content)
                structures[uniprot_id] = destination
                break
            except requests.RequestException as exc:
                if attempt == 3:
                    logger.error(
                        "Failed to download AlphaFold structure %s after 3 attempts: %s",
                        uniprot_id,
                        exc,
                    )
                    structures[uniprot_id] = None
                else:
                    logger.warning(
                        "AlphaFold download attempt %d failed for %s: %s",
                        attempt,
                        uniprot_id,
                        exc,
                    )
                    time.sleep(0.1 * attempt)
    return structures


def _normalize_values(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    normalized = np.zeros(values.shape, dtype=float)
    finite = np.isfinite(values)
    if not finite.any():
        return normalized
    minimum = float(np.min(values[finite]))
    maximum = float(np.max(values[finite]))
    if math.isclose(minimum, maximum):
        normalized[finite] = 100.0 if not math.isclose(maximum, 0.0) else 0.0
    else:
        normalized[finite] = (values[finite] - minimum) / (maximum - minimum) * 100.0
    return normalized


def encode_bfactor(
    pdb_path: Path,
    per_residue_values: np.ndarray,
    output_path: Path,
    residue_offset: int = 1,
) -> Path:
    """Replace ATOM-record B-factors with normalized per-residue values."""

    values = np.asarray(per_residue_values, dtype=float)
    normalized = _normalize_values(values)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_lines: list[str] = []

    for original in pdb_path.read_text(encoding="utf-8").splitlines(keepends=True):
        line = original.rstrip("\r\n")
        newline = original[len(line) :]
        if line.startswith("ATOM  "):
            try:
                residue_number = int(line[22:26])
            except ValueError:
                output_lines.append(original)
                continue
            index = residue_number - residue_offset
            value = normalized[index] if 0 <= index < len(normalized) else 0.0
            if len(line) < 66:
                line = line.ljust(66)
            line = f"{line[:60]}{value:6.2f}{line[66:]}"
            output_lines.append(line + newline)
        else:
            output_lines.append(original)

    output_path.write_text("".join(output_lines), encoding="utf-8", newline="")
    return output_path


def encode_delta_entropy_as_bfactor(
    pdb_path: Path,
    delta_entropy: np.ndarray,
    domain_annotations: dict[str, tuple[int, int]],
    output_path: Path,
) -> Path:
    """Encode delta entropy only for residues inside annotated domains."""

    source = np.asarray(delta_entropy, dtype=float)
    masked = np.full(source.shape, np.nan, dtype=float)
    for bounds in domain_annotations.values():
        start, end = int(bounds[0]), int(bounds[1])
        masked[max(0, start - 1) : min(len(source), end)] = source[
            max(0, start - 1) : min(len(source), end)
        ]
    return encode_bfactor(pdb_path, masked, output_path)


def encode_selection_pvalue_as_bfactor(
    pdb_path: Path,
    site_pvalues: dict[int, float],
    output_path: Path,
) -> Path:
    """Encode capped negative log10 selection p-values as normalized B-factors."""

    max_residue = max(site_pvalues, default=0)
    values = np.zeros(max_residue, dtype=float)
    for residue, p_value in site_pvalues.items():
        if residue < 1:
            continue
        safe_p = max(float(p_value), 0.001)
        values[residue - 1] = min(3.0, -math.log10(safe_p))
    return encode_bfactor(pdb_path, values, output_path)


def _object_name(identifier: str) -> str:
    species = SPECIES_NAMES.get(identifier, identifier)
    cleaned = re.sub(r"[^A-Za-z0-9_]+", "_", species).strip("_").lower()
    return f"{cleaned}_LOX"


def _positive_bfactor_residues(pdb_path: Path) -> list[int]:
    residues: set[int] = set()
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM  "):
            continue
        try:
            if float(line[60:66]) > 0:
                residues.add(int(line[22:26]))
        except ValueError:
            continue
    return sorted(residues)


def generate_pymol_script(
    pdb_paths: dict[str, Path],
    output_dir: Path,
    color_scheme: str = "delta_entropy",
) -> Path:
    """Generate a PyMOL script for a publication-quality structural figure."""

    output_dir.mkdir(parents=True, exist_ok=True)
    script_path = output_dir / "lox_selection_mapping.pml"
    png_path = (output_dir / "lox_selection_mapped.png").resolve()
    valid_paths = {
        identifier: Path(path)
        for identifier, path in pdb_paths.items()
        if path is not None
    }
    if not valid_paths:
        raise StructureError("No PDB structures were supplied for PyMOL rendering")

    human_id = "P28300" if "P28300" in valid_paths else next(iter(valid_paths))
    human_object = _object_name(human_id)
    selected_sites = _positive_bfactor_residues(valid_paths[human_id])
    selected_expression = "+".join(map(str, selected_sites)) if selected_sites else "none"

    lines = [
        "# LOXEvoScan - Structural mapping of selection signals",
        "# Generated by structure.py",
        "bg_color white",
        "set ray_opaque_background, 0",
        "set cartoon_fancy_helices, 1",
        "",
        "# Load structures",
    ]
    for identifier, path in valid_paths.items():
        lines.append(f"# {identifier} ({SPECIES_NAMES.get(identifier, identifier)})")
        lines.append(f'load "{path.resolve().as_posix()}", {_object_name(identifier)}')

    lines.extend(
        [
            "",
            "# Show structures",
            "show cartoon, all",
            "hide lines, all",
            "",
            f"# Color by B-factor ({color_scheme})",
        ]
    )
    for identifier in valid_paths:
        lines.append(
            f"spectrum b, blue_white_red, {_object_name(identifier)}, minimum=0, maximum=100"
        )
    lines.extend(
        [
            "",
            "# Highlight BMP-1 cleavage site",
            f"select bmp1_site, {human_object} and resi 165-170",
            "show spheres, bmp1_site",
            "color yellow, bmp1_site",
            "",
            "# Highlight positively selected sites encoded with non-zero B-factor",
            f"select pos_selected, {human_object} and resi {selected_expression}",
            "show sticks, pos_selected",
            "color magenta, pos_selected",
            "",
            "# CRL domain",
            f"select crl_domain, {human_object} and resi 169-250",
            "show cartoon, crl_domain",
            "set cartoon_color, cyan, crl_domain",
            f"show ribbon, {human_object} and not crl_domain",
            "",
            "ray 1200, 900",
            f'png "{png_path.as_posix()}"',
            "",
        ]
    )
    script_path.write_text("\n".join(lines), encoding="utf-8")
    return script_path


def analyze_site_exposure(pdb_path: Path, selected_sites: list[int]) -> dict[int, dict[str, Any]]:
    """Estimate residue exposure from the number of nearby C-alpha atoms."""

    structure = PDBParser(QUIET=True).get_structure("LOX", str(pdb_path))
    ca_by_residue: dict[int, Any] = {}
    for residue in structure.get_residues():
        if residue.id[0] == " " and "CA" in residue:
            ca_by_residue[int(residue.id[1])] = residue["CA"]
    neighbor_search = NeighborSearch(list(ca_by_residue.values()))
    cleavage_atom = ca_by_residue.get(168)

    results: dict[int, dict[str, Any]] = {}
    for site in selected_sites:
        atom = ca_by_residue.get(int(site))
        if atom is None:
            continue
        neighbors = [
            neighbor
            for neighbor in neighbor_search.search(atom.coord, 8.0, level="A")
            if neighbor is not atom and neighbor.get_name() == "CA"
        ]
        distance = (
            float(np.linalg.norm(atom.coord - cleavage_atom.coord))
            if cleavage_atom is not None
            else float("inf")
        )
        results[int(site)] = {
            "exposed": len(neighbors) < 15,
            "neighbor_count": len(neighbors),
            "distance_to_168": distance,
        }
    return results


def _site_pvalues(selection_results: SelectionResults) -> dict[int, float]:
    site_pvalues: dict[int, float] = {}
    for section in ("positive_sites", "strict_positive_sites"):
        for site in selection_results.fel.get(section, []):
            codon = int(site.get("codon", site.get("site", 0)))
            if codon:
                site_pvalues[codon] = min(
                    site_pvalues.get(codon, 1.0), float(site.get("p_value", 1.0))
                )
    for site in selection_results.fubar.get("positive_sites", []):
        codon = int(site.get("codon", site.get("site", 0)))
        posterior = float(site.get("posterior_probability", 0.0))
        if codon and posterior:
            site_pvalues[codon] = min(
                site_pvalues.get(codon, 1.0), max(0.001, 1.0 - posterior)
            )
    return {site: p_value for site, p_value in site_pvalues.items() if p_value < 0.05}


def generate_structure_report(
    species_pdb_paths: dict[str, Path | None],
    delta_entropy: np.ndarray,
    selection_results: SelectionResults,
    domain_annotations: dict[str, tuple[int, int]],
    output_dir: Path,
) -> dict[str, Any]:
    """Encode signals, generate PyMOL commands, and summarize structural context."""

    output_dir.mkdir(parents=True, exist_ok=True)
    available = {
        identifier: Path(path)
        for identifier, path in species_pdb_paths.items()
        if path is not None and Path(path).exists()
    }
    missing = [identifier for identifier in species_pdb_paths if identifier not in available]
    if missing:
        downloaded = download_alphafold_structures(missing, output_dir / "alphafold")
        available.update(
            {
                identifier: path
                for identifier, path in downloaded.items()
                if path is not None
            }
        )
    if not available:
        raise StructureError("No AlphaFold structures are available for structural analysis")

    encoded: dict[str, Path] = {}
    for identifier, pdb_path in available.items():
        encoded_path = output_dir / f"{identifier}_delta_entropy.pdb"
        encoded[identifier] = encode_delta_entropy_as_bfactor(
            pdb_path,
            delta_entropy,
            domain_annotations,
            encoded_path,
        )

    site_pvalues = _site_pvalues(selection_results)
    human_id = "P28300" if "P28300" in available else next(iter(available))
    selection_path = output_dir / f"{human_id}_selection.pdb"
    encode_selection_pvalue_as_bfactor(
        available[human_id],
        site_pvalues,
        selection_path,
    )
    pymol_paths = dict(encoded)
    pymol_paths[human_id] = selection_path
    script_path = generate_pymol_script(pymol_paths, output_dir, "selection_pvalue")

    ranked_sites = sorted(site_pvalues, key=site_pvalues.get)[:5]
    exposure = analyze_site_exposure(available[human_id], ranked_sites)
    pro_start, pro_end = domain_annotations.get("propeptide", (22, 168))
    crl_start, crl_end = domain_annotations.get(
        "crl_domain", domain_annotations.get("CRL", (169, 250))
    )
    propeptide_sites = [
        site for site in site_pvalues if int(pro_start) <= site <= int(pro_end)
    ]
    crl_sites = [site for site in site_pvalues if int(crl_start) <= site <= int(crl_end)]
    exposed_propeptide = [
        site for site in propeptide_sites if exposure.get(site, {}).get("exposed")
    ]

    return {
        "available_structures": {key: str(value) for key, value in available.items()},
        "encoded_structures": {key: str(value) for key, value in encoded.items()},
        "pymol_script": str(script_path),
        "selected_propeptide_sites_surface_exposed": exposed_propeptide,
        "all_selected_propeptide_sites_exposed": bool(propeptide_sites)
        and len(exposed_propeptide) == len(propeptide_sites),
        "top5_selected_site_distances_to_168": {
            site: exposure.get(site, {}).get("distance_to_168") for site in ranked_sites
        },
        "selected_crl_interface_sites": crl_sites,
        "selected_crl_sites_in_interface": bool(crl_sites),
        "site_exposure": exposure,
    }

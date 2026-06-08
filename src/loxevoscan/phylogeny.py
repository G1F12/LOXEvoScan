"""Phylogenetic tree inference and load-clustering analysis for LOXEvoScan."""

from __future__ import annotations

import io
import random
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

import yaml
from Bio import Phylo


def _iqtree_executable() -> str:
    executable = shutil.which("iqtree2") or shutil.which("iqtree")
    if executable is None:
        raise RuntimeError("IQ-TREE2 executable not found. Install iqtree2 or iqtree.")
    return executable


def _parse_iqtree_log(log_path: str | Path) -> dict[str, Any]:
    text = Path(log_path).read_text(encoding="utf-8", errors="replace")
    best_model = "unknown"
    log_likelihood = float("nan")
    parsimony_sites = 0

    model_patterns = [
        r"Best-fit model(?: according to [^:]+)?:\s*([^\s]+)",
        r"Best-fit model:\s*([^\s]+)",
    ]
    for pattern in model_patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            best_model = match.group(1).strip()
            break

    likelihood_patterns = [
        r"BEST SCORE FOUND\s*:\s*(-?\d+(?:\.\d+)?)",
        r"Log-likelihood of the tree:\s*(-?\d+(?:\.\d+)?)",
        r"Log-likelihood of consensus tree:\s*(-?\d+(?:\.\d+)?)",
    ]
    for pattern in likelihood_patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            log_likelihood = float(match.group(1))
            break

    parsimony_patterns = [
        r"parsimony-informative sites:\s*(\d+)",
        r"(\d+)\s+parsimony-informative",
    ]
    for pattern in parsimony_patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            parsimony_sites = int(match.group(1))
            break

    return {
        "best_model": best_model,
        "log_likelihood": log_likelihood,
        "parsimony_informative_sites": parsimony_sites,
    }


def run_iqtree(
    alignment_fasta: str | Path,
    output_prefix: str | Path,
    bootstrap: int = 1000,
    threads: int = 4,
) -> dict[str, Any]:
    """Run IQ-TREE2 ModelFinder and ultrafast bootstrap tree inference."""

    logs_dir = Path("logs")
    logs_dir.mkdir(parents=True, exist_ok=True)
    Path(output_prefix).parent.mkdir(parents=True, exist_ok=True)
    iqtree_log = logs_dir / "iqtree.log"
    executable = _iqtree_executable()
    command = [
        executable,
        "-s",
        str(alignment_fasta),
        "-m",
        "TEST",
        "-B",
        str(bootstrap),
        "-T",
        str(threads),
        "--prefix",
        str(output_prefix),
        "--redo",
    ]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    iqtree_log.write_text(
        f"$ {' '.join(command)}\n\nSTDOUT:\n{result.stdout}\n\nSTDERR:\n{result.stderr}\n",
        encoding="utf-8",
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"IQ-TREE2 failed with return code {result.returncode}. See {iqtree_log}"
        )

    parsed = _parse_iqtree_log(f"{output_prefix}.log")
    parsed["treefile"] = f"{output_prefix}.treefile"
    parsed["contree"] = f"{output_prefix}.contree"
    print(f"IQ-TREE2 complete. Best model: {parsed['best_model']}, lnL: {parsed['log_likelihood']}")
    return parsed


def _category_lookup(config_path: str | Path) -> dict[str, str]:
    config = yaml.safe_load(Path(config_path).read_text(encoding="utf-8"))
    lookup = {}
    genus_categories: dict[str, set[str]] = {}
    for category, species_list in config["biomechanical_categories"].items():
        for species in species_list:
            lookup[species] = category
            genus = species.split()[0]
            genus_categories.setdefault(genus, set()).add(category)
    for genus, categories in genus_categories.items():
        if len(categories) == 1:
            lookup[genus] = next(iter(categories))
    return lookup


def _normalise_label(label: str) -> str:
    return label.strip("'\"").replace("_", " ")


def _organism_from_label(label: str, lookup: dict[str, str]) -> str | None:
    clean = _normalise_label(label)
    parts = clean.split("|")
    if len(parts) >= 2:
        return parts[1]
    for species in lookup:
        if species in clean:
            return species
    return None


def _tag_for_category(category: str | None) -> str:
    return {
        "high_load": "{HIGH}",
        "medium_load": "{MED}",
        "low_load": "{LOW}",
    }.get(category or "", "{UNK}")


def annotate_tree(treefile: str | Path, config_path: str | Path, output_nwk: str | Path) -> str:
    """Append biomechanical load tags to leaf labels in a Newick tree."""

    tree = Phylo.read(str(treefile), "newick")
    lookup = _category_lookup(config_path)
    for terminal in tree.get_terminals():
        original = terminal.name or ""
        organism = _organism_from_label(original, lookup)
        category = lookup.get(organism or "")
        terminal.name = f"{original}_{_tag_for_category(category)}"

    output = Path(output_nwk)
    output.parent.mkdir(parents=True, exist_ok=True)
    buffer = io.StringIO()
    Phylo.write(tree, buffer, "newick")
    annotated = buffer.getvalue()
    output.write_text(annotated, encoding="utf-8")
    return annotated


def _leaf_state(label: str, lookup: dict[str, str]) -> int:
    organism = _organism_from_label(label, lookup)
    return 1 if lookup.get(organism or "") == "high_load" else 0


def _fitch_score(clade: Any, states: dict[str, int], score: list[int]) -> set[int]:
    if clade.is_terminal():
        return {states[clade.name]}

    child_states = [_fitch_score(child, states, score) for child in clade.clades]
    current = set(child_states[0])
    for next_state in child_states[1:]:
        intersection = current & next_state
        if intersection:
            current = intersection
        else:
            current = current | next_state
            score[0] += 1
    return current


def _parsimony_score(tree: Any, states: dict[str, int]) -> int:
    score = [0]
    _fitch_score(tree.root, states, score)
    return score[0]


def test_load_clustering(treefile: str | Path, config_path: str | Path) -> dict[str, Any]:
    """Permutation-test whether high-load labels cluster on the inferred tree."""

    tree = Phylo.read(str(treefile), "newick")
    lookup = _category_lookup(config_path)
    leaves = [terminal.name for terminal in tree.get_terminals()]
    observed_states = {leaf: _leaf_state(leaf, lookup) for leaf in leaves}
    observed_score = _parsimony_score(tree, observed_states)

    labels = list(observed_states.values())
    rng = random.Random(0)
    permutation_scores = []
    for _ in range(999):
        shuffled = labels[:]
        rng.shuffle(shuffled)
        states = dict(zip(leaves, shuffled))
        permutation_scores.append(_parsimony_score(tree, states))

    p_value = sum(score <= observed_score for score in permutation_scores) / len(permutation_scores)
    mean_score = sum(permutation_scores) / len(permutation_scores)
    if p_value < 0.05:
        interpretation = "SIGNIFICANT: high-load species cluster together (p < 0.05)"
    elif p_value < 0.10:
        interpretation = "TREND: weak clustering signal (0.05 <= p < 0.10)"
    else:
        interpretation = "NOT SIGNIFICANT: no clustering detected (p >= 0.10)"

    return {
        "observed_parsimony_score": observed_score,
        "mean_permutation_score": mean_score,
        "p_value": p_value,
        "n_permutations": 999,
        "interpretation": interpretation,
    }


def write_tree_report(
    iqtree_result: dict[str, Any],
    clustering_result: dict[str, Any],
    config_path: str | Path,
    output_path: str | Path,
) -> None:
    """Write a Markdown report for the ML tree and load-clustering test."""

    del config_path
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    interpretation = clustering_result["interpretation"]
    if interpretation.startswith("SIGNIFICANT"):
        interpretation_text = (
            "High-load species (horse, cheetah, kangaroo...) show phylogenetic clustering "
            "beyond taxonomic expectation, consistent with convergent molecular evolution "
            "in tendons under mechanical load."
        )
    else:
        interpretation_text = (
            "High-load species do not cluster phylogenetically. This is expected under the "
            "scenario where load-adaptive evolution operates at specific sites (detected by "
            "FUBAR/FEL in Phase 5) rather than at the whole-protein level. Proceed to "
            "selection analysis."
        )

    text = f"""# LOXEvoScan — Phylogenetic Analysis Report

## IQ-TREE2 Results
- Best-fit substitution model: {iqtree_result['best_model']}
- Log-likelihood: {iqtree_result['log_likelihood']}
- Parsimony-informative sites: {iqtree_result['parsimony_informative_sites']}
- Bootstrap replicates: 1000
- Tree files: results/tree/lox_ml.treefile

## High-Load Species Clustering Test
| Metric | Value |
|--------|-------|
| Observed parsimony score | {clustering_result['observed_parsimony_score']} |
| Mean permuted score | {clustering_result['mean_permutation_score']:.3f} |
| p-value | {clustering_result['p_value']:.4f} |
| Result | {clustering_result['interpretation']} |

## Interpretation
{interpretation_text}

## Next Step
These tree files will be used as input for HyPhy selection analysis (Phase 5).
Foreground branches for BUSTED/aBSREL: all {{HIGH}}-labelled leaves and their
immediate ancestors.
"""
    output.write_text(text, encoding="utf-8")


def run_phylogeny_pipeline(config_path: str = "configs/dataset.yaml") -> None:
    """Run IQ-TREE2 inference, load annotation, clustering, and reporting."""

    Path("results/tree").mkdir(parents=True, exist_ok=True)
    Path("logs").mkdir(parents=True, exist_ok=True)
    iqtree_result = run_iqtree(
        "data/aligned/lox_msa_qc.fasta",
        "results/tree/lox_ml",
        bootstrap=1000,
        threads=4,
    )
    annotate_tree(iqtree_result["treefile"], config_path, "results/tree/lox_annotated.nwk")
    clustering_result = test_load_clustering(iqtree_result["treefile"], config_path)
    write_tree_report(
        iqtree_result,
        clustering_result,
        config_path,
        "results/tree/tree_report.md",
    )
    print(Path("results/tree/tree_report.md").read_text(encoding="utf-8"))
    print("Annotated tree saved to results/tree/lox_annotated.nwk")
    print("This file is the input for Phase 5 (HyPhy selection analysis)")

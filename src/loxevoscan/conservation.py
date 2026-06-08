"""Conservation and delta-entropy analysis for LOXEvoScan."""

from __future__ import annotations

import math
from collections import Counter
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import pandas as pd
import yaml
from Bio import SeqIO

DOMAINS = ("signal_peptide", "propeptide", "crl_domain", "catalytic_core")
DOMAIN_TITLES = {
    "signal_peptide": "Signal Peptide",
    "propeptide": "Propeptide",
    "crl_domain": "CRL Domain",
    "catalytic_core": "Catalytic Core",
}


def shannon_entropy(column_residues: list[str]) -> float:
    """Calculate Shannon entropy for one alignment column, ignoring gaps."""

    residues = [residue for residue in column_residues if residue != "-"]
    if len(residues) < 2:
        return 0.0

    total = len(residues)
    counts = Counter(residues)
    entropy = -sum((count / total) * math.log2(count / total) for count in counts.values())
    return round(entropy, 4)


def _organism_from_header(header: str) -> str:
    parts = header.split("|")
    return parts[1] if len(parts) >= 2 else header


def _records_for_subset(alignment_fasta: str | Path, species_subset: list[str] | None) -> list[Any]:
    records = list(SeqIO.parse(str(alignment_fasta), "fasta"))
    if species_subset is None:
        return records
    return [
        record
        for record in records
        if any(species in _organism_from_header(record.description) for species in species_subset)
    ]


def compute_conservation_profile(
    alignment_fasta: str | Path,
    species_subset: list[str] | None = None,
) -> pd.DataFrame:
    """Compute per-column entropy, dominant residue, and gap statistics."""

    records = _records_for_subset(alignment_fasta, species_subset)
    n_sequences = len(records)
    if n_sequences < 2:
        raise ValueError(f"Too few sequences for conservation analysis: {n_sequences}")

    sequences = [str(record.seq) for record in records]
    alignment_length = len(sequences[0])
    rows = []

    for index in range(alignment_length):
        column = [sequence[index] for sequence in sequences]
        non_gap = [residue for residue in column if residue != "-"]
        counts = Counter(non_gap)
        if counts:
            dominant_residue, dominant_count = counts.most_common(1)[0]
            dominant_fraction = dominant_count / len(non_gap)
        else:
            dominant_residue = "-"
            dominant_fraction = 0.0

        rows.append(
            {
                "position": index + 1,
                "entropy": shannon_entropy(column),
                "n_sequences": n_sequences,
                "dominant_residue": dominant_residue,
                "dominant_fraction": dominant_fraction,
                "gap_fraction": column.count("-") / n_sequences,
            }
        )

    return pd.DataFrame(
        rows,
        columns=[
            "position",
            "entropy",
            "n_sequences",
            "dominant_residue",
            "dominant_fraction",
            "gap_fraction",
        ],
    )


def compute_delta_entropy(
    profile_all: pd.DataFrame,
    profile_high: pd.DataFrame,
    profile_low: pd.DataFrame,
) -> pd.DataFrame:
    """Calculate high-load minus low-load entropy for each alignment position."""

    if not (len(profile_all) == len(profile_high) == len(profile_low)):
        raise ValueError("Profiles must have the same number of rows")

    delta = pd.DataFrame(
        {
            "position": profile_all["position"].to_numpy(),
            "entropy_all": profile_all["entropy"].to_numpy(),
            "entropy_high": profile_high["entropy"].to_numpy(),
            "entropy_low": profile_low["entropy"].to_numpy(),
        }
    )
    delta["delta_entropy"] = delta["entropy_high"] - delta["entropy_low"]
    delta["abs_delta"] = delta["delta_entropy"].abs()
    return delta.sort_values("abs_delta", ascending=False).reset_index(drop=True)


def _load_categories(config_path: str | Path) -> tuple[list[str], list[str]]:
    config = yaml.safe_load(Path(config_path).read_text(encoding="utf-8"))
    categories = config["biomechanical_categories"]
    return categories["high_load"], categories["low_load"]


def run_conservation_analysis(
    segments_dir: str | Path,
    config_path: str | Path,
    output_dir: str | Path,
) -> dict[str, dict[str, Any]]:
    """Run conservation and delta-entropy analysis for all LOX domains."""

    high_load_species, low_load_species = _load_categories(config_path)
    segments_path = Path(segments_dir)
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    summary: dict[str, dict[str, Any]] = {}
    combined_all = []
    combined_high = []
    combined_low = []
    combined_delta = []

    for domain in DOMAINS:
        fasta = segments_path / f"{domain}.fasta"
        profile_all = compute_conservation_profile(fasta)
        profile_high = compute_conservation_profile(fasta, species_subset=high_load_species)
        profile_low = compute_conservation_profile(fasta, species_subset=low_load_species)
        delta = compute_delta_entropy(profile_all, profile_high, profile_low)

        profile_all.to_csv(output_path / f"{domain}_conservation_all.csv", index=False)
        profile_high.to_csv(output_path / f"{domain}_conservation_high.csv", index=False)
        profile_low.to_csv(output_path / f"{domain}_conservation_low.csv", index=False)
        delta.to_csv(output_path / f"{domain}_delta_entropy.csv", index=False)

        for frame, collection in (
            (profile_all, combined_all),
            (profile_high, combined_high),
            (profile_low, combined_low),
            (delta, combined_delta),
        ):
            tagged = frame.copy()
            tagged.insert(0, "domain", domain)
            collection.append(tagged)

        summary[domain] = {
            "mean_entropy_all": float(profile_all["entropy"].mean()),
            "mean_entropy_high": float(profile_high["entropy"].mean()),
            "mean_entropy_low": float(profile_low["entropy"].mean()),
            "mean_delta_entropy": float(delta["delta_entropy"].mean()),
            "top5_variable_positions": delta["position"].head(5).astype(int).tolist(),
            "n_positions": int(len(profile_all)),
        }

    pd.concat(combined_all, ignore_index=True).to_csv(
        output_path / "conservation_all.csv", index=False
    )
    pd.concat(combined_high, ignore_index=True).to_csv(
        output_path / "conservation_high_load.csv", index=False
    )
    pd.concat(combined_low, ignore_index=True).to_csv(
        output_path / "conservation_low_load.csv", index=False
    )
    pd.concat(combined_delta, ignore_index=True).to_csv(
        output_path / "delta_entropy.csv", index=False
    )

    return summary


def _csv_output_dir(output_path: str | Path) -> Path:
    return Path(output_path).parent


def plot_conservation(
    summary_dict: dict[str, dict[str, Any]],
    segments_dir: str | Path,
    config_path: str | Path,
    output_path: str | Path,
) -> None:
    """Plot entropy profiles and delta-entropy profiles for all domains."""

    del summary_dict, segments_dir, config_path
    output = Path(output_path)
    csv_dir = _csv_output_dir(output)
    output.parent.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(4, 2, figsize=(14, 16), dpi=150)
    for row, domain in enumerate(DOMAINS):
        title = DOMAIN_TITLES[domain]
        profile_all = pd.read_csv(csv_dir / f"{domain}_conservation_all.csv")
        profile_high = pd.read_csv(csv_dir / f"{domain}_conservation_high.csv")
        profile_low = pd.read_csv(csv_dir / f"{domain}_conservation_low.csv")
        delta = pd.read_csv(csv_dir / f"{domain}_delta_entropy.csv").sort_values("position")

        ax_left = axes[row, 0]
        ax_left.plot(
            profile_all["position"],
            profile_all["entropy"],
            color="blue",
            label="All species",
        )
        ax_left.plot(profile_high["position"], profile_high["entropy"], "r--", label="High load")
        ax_left.plot(profile_low["position"], profile_low["entropy"], "g--", label="Low load")
        ax_left.set_ylim(0, 4.5)
        ax_left.set_ylabel("Shannon Entropy (bits)")
        ax_left.set_xlabel("Alignment position")
        ax_left.set_title(f"{title} — Entropy Profile")
        ax_left.legend()

        ax_right = axes[row, 1]
        colors = ["red" if value > 0 else "blue" for value in delta["delta_entropy"]]
        ax_right.bar(delta["position"], delta["delta_entropy"], color=colors)
        ax_right.axhline(0, color="black", linewidth=0.5)
        ax_right.set_ylabel("Delta Entropy (High − Low)")
        ax_right.set_xlabel("Alignment position")
        ax_right.set_title(f"{title} — Delta Entropy")

    fig.suptitle("LOXEvoScan — Conservation Analysis Across Biomechanical Load Groups", fontsize=14)
    fig.text(
        0.5,
        0.01,
        "Negative delta = more conserved in high-load species (candidate for selection)",
        ha="center",
        fontsize=10,
    )
    fig.tight_layout(rect=(0, 0.03, 1, 0.97))
    fig.savefig(output, dpi=150)
    plt.close(fig)
    print(f"Plot saved to {output}")


def _domain_direction(mean_delta: float) -> str:
    if mean_delta < 0:
        return "more conserved in high-load species"
    if mean_delta > 0:
        return "more variable in high-load species"
    return "no mean entropy shift between load groups"


def write_conservation_report(
    summary_dict: dict[str, dict[str, Any]],
    output_path: str | Path,
) -> None:
    """Write a Markdown report summarizing conservation and delta-entropy results."""

    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)

    catalytic_entropy = summary_dict["catalytic_core"]["mean_entropy_all"]
    lowest_domain = min(summary_dict, key=lambda domain: summary_dict[domain]["mean_entropy_all"])
    expectation = "CONFIRMED" if lowest_domain == "catalytic_core" else "VIOLATED"

    lines = [
        "# LOXEvoScan — Conservation Analysis Report",
        "",
        "## Summary Table",
        "| Domain | Mean H (all) | Mean H (high) | Mean H (low) | Mean ΔH | "
        "Top variable positions |",
        "|--------|-------------|---------------|--------------|---------|----------------------|",
    ]
    for domain in DOMAINS:
        values = summary_dict[domain]
        top_positions = ", ".join(str(position) for position in values["top5_variable_positions"])
        lines.append(
            f"| {DOMAIN_TITLES[domain]} | {values['mean_entropy_all']:.3f} | "
            f"{values['mean_entropy_high']:.3f} | {values['mean_entropy_low']:.3f} | "
            f"{values['mean_delta_entropy']:.3f} | {top_positions} |"
        )

    pro = summary_dict["propeptide"]
    crl = summary_dict["crl_domain"]
    lines.extend(
        [
            "",
            "## Key Findings",
            "",
            "### Expected pattern (negative control validation)",
            "Catalytic core should show lowest entropy across all groups.",
            (
                f"{expectation}: catalytic_core mean entropy is {catalytic_entropy:.3f}; "
                f"lowest observed domain is {DOMAIN_TITLES[lowest_domain]} "
                f"({summary_dict[lowest_domain]['mean_entropy_all']:.3f})."
            ),
            "",
            "### Propeptide analysis",
            (
                f"Mean delta-entropy is {pro['mean_delta_entropy']:.3f}, indicating "
                f"{_domain_direction(pro['mean_delta_entropy'])}. Top positions by |delta|: "
                f"{', '.join(str(position) for position in pro['top5_variable_positions'])}."
            ),
            "",
            "### CRL domain analysis",
            (
                f"Mean delta-entropy is {crl['mean_delta_entropy']:.3f}, indicating "
                f"{_domain_direction(crl['mean_delta_entropy'])}. Top positions by |delta|: "
                f"{', '.join(str(position) for position in crl['top5_variable_positions'])}."
            ),
            "",
            "## Interpretation",
        ]
    )

    strongest = min(
        ("propeptide", "crl_domain"),
        key=lambda domain: summary_dict[domain]["mean_delta_entropy"],
    )
    lines.append(
        f"{DOMAIN_TITLES[strongest]} shows the strongest mean high-load conservation "
        "shift among the target domains. Negative delta-entropy positions identify "
        "candidate residues where high-load species are more constrained than "
        "low-load species. These patterns support follow-up selection testing focused "
        "on propeptide and CRL residues with the largest absolute delta-entropy values."
    )
    lines.append("")
    output.write_text("\n".join(lines), encoding="utf-8")

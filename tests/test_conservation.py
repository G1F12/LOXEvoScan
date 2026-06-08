import pandas as pd

from loxevoscan.conservation import (
    compute_conservation_profile,
    compute_delta_entropy,
    shannon_entropy,
    write_conservation_report,
)


def _write_fasta(path, records):
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n{sequence}\n")


def test_shannon_entropy_uniform():
    assert shannon_entropy(["A", "C", "G", "T"]) == 2.0


def test_shannon_entropy_conserved():
    assert shannon_entropy(["A", "A", "A", "A"]) == 0.0


def test_shannon_entropy_ignores_gaps():
    assert shannon_entropy(["A", "A", "-", "-"]) == 0.0


def test_shannon_entropy_empty_column():
    assert shannon_entropy(["-", "-", "-"]) == 0.0


def test_compute_profile_correct_length(tmp_path):
    fasta = tmp_path / "alignment.fasta"
    records = [
        (f"SEQ{i}|Species {i}|medium_load|len=20", "ACDEFGHIKLMNPQRSTVWY")
        for i in range(5)
    ]
    _write_fasta(fasta, records)

    profile = compute_conservation_profile(fasta)

    assert len(profile) == 20
    assert list(profile.columns) == [
        "position",
        "entropy",
        "n_sequences",
        "dominant_residue",
        "dominant_fraction",
        "gap_fraction",
    ]


def test_compute_profile_filters_by_species(tmp_path):
    fasta = tmp_path / "alignment.fasta"
    _write_fasta(
        fasta,
        [
            ("A1|Equus caballus|high_load|len=4", "AAAA"),
            ("A2|Acinonyx jubatus|high_load|len=4", "AAAC"),
            ("A3|Homo sapiens|medium_load|len=4", "CCCC"),
            ("A4|Bos taurus|medium_load|len=4", "GGGG"),
        ],
    )

    profile = compute_conservation_profile(
        fasta, species_subset=["Equus caballus", "Acinonyx jubatus"]
    )

    assert profile["n_sequences"].iloc[0] == 2
    assert profile["dominant_residue"].iloc[0] == "A"


def test_delta_entropy_calculation():
    profile_all = pd.DataFrame({"position": [1, 2], "entropy": [0.75, 1.75]})
    profile_high = pd.DataFrame({"position": [1, 2], "entropy": [1.0, 2.0]})
    profile_low = pd.DataFrame({"position": [1, 2], "entropy": [0.5, 1.5]})

    delta = compute_delta_entropy(profile_all, profile_high, profile_low).sort_values("position")

    assert delta["delta_entropy"].tolist() == [0.5, 0.5]


def test_delta_entropy_negative_values():
    profile_all = pd.DataFrame({"position": [1, 2], "entropy": [0.75, 1.75]})
    profile_high = pd.DataFrame({"position": [1, 2], "entropy": [0.2, 1.0]})
    profile_low = pd.DataFrame({"position": [1, 2], "entropy": [0.5, 1.5]})

    delta = compute_delta_entropy(profile_all, profile_high, profile_low).sort_values("position")

    assert delta["delta_entropy"].tolist() == [-0.3, -0.5]


def test_conservation_report_contains_all_domains(tmp_path):
    output = tmp_path / "report.md"
    summary = {
        domain: {
            "mean_entropy_all": value,
            "mean_entropy_high": value + 0.1,
            "mean_entropy_low": value + 0.2,
            "mean_delta_entropy": -0.1,
            "top5_variable_positions": [1, 2, 3, 4, 5],
            "n_positions": 10,
        }
        for domain, value in {
            "signal_peptide": 0.4,
            "propeptide": 0.3,
            "crl_domain": 0.2,
            "catalytic_core": 0.1,
        }.items()
    }

    write_conservation_report(summary, output)
    text = output.read_text(encoding="utf-8")

    assert "Signal Peptide" in text
    assert "Propeptide" in text
    assert "CRL Domain" in text
    assert "Catalytic Core" in text

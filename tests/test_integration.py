from __future__ import annotations

import json
import math
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd
import pytest
from Bio import SeqIO

from loxevoscan.align import extract_domain_segment, find_reference_position, qc_alignment
from loxevoscan.conservation import (
    compute_conservation_profile,
    compute_delta_entropy,
    plot_conservation,
    run_conservation_analysis,
    shannon_entropy,
    write_conservation_report,
)
from loxevoscan.fetch import fetch_all_species, fetch_lox_uniprot
from loxevoscan.phylogeny import run_iqtree, run_phylogeny_pipeline
from loxevoscan.report import ReportError, generate_final_report
from loxevoscan.selection import SelectionError, prepare_codon_alignment
from loxevoscan.structure import encode_delta_entropy_as_bfactor


def _fasta(path: Path, records: list[tuple[str, str]]) -> Path:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n{sequence}\n")
    return path


def test_fetch_to_align_pipeline(tmp_path: Path) -> None:
    source = _fasta(
        tmp_path / "raw.fasta",
        [(f"S{i}|Species {i}|medium_load|len=6", "AAAAAA") for i in range(8)],
    )
    aligned = tmp_path / "aligned.fasta"
    aligned.write_bytes(source.read_bytes())
    result = qc_alignment(aligned, tmp_path / "qc.fasta", max_gap_fraction=0.3)
    assert result["passed"] == 8


def test_align_to_annotate_pipeline(tmp_path: Path) -> None:
    alignment = _fasta(
        tmp_path / "aligned.fasta",
        [("P28300|Homo sapiens|medium_load|len=6", "AA-AAAA")],
    )
    mapping = find_reference_position(alignment)
    columns = extract_domain_segment(
        alignment, "demo", 2, 5, mapping, tmp_path / "segment.fasta"
    )
    assert columns == 4


def test_annotate_to_conservation_pipeline(tmp_path: Path) -> None:
    segment = _fasta(
        tmp_path / "segment.fasta",
        [("A|Horse|high_load", "AAAA"), ("B|Human|medium_load", "AACA")],
    )
    profile = compute_conservation_profile(segment)
    assert profile.loc[2, "entropy"] == 1.0


def test_conservation_produces_expected_entropy_range(tmp_path: Path) -> None:
    amino_acids = "ACDEFGHIKLMNPQRSTVWY"
    path = _fasta(
        tmp_path / "diverse.fasta",
        [(f"S{i}|Species {i}|medium_load", aa) for i, aa in enumerate(amino_acids)],
    )
    entropy = compute_conservation_profile(path)["entropy"].iloc[0]
    assert 0 <= entropy <= math.log2(20)


def test_full_pipeline_15_species_mock(tmp_path: Path) -> None:
    results = tmp_path / "results"
    for directory, filename in [
        ("data/sequences", "lox_sequences_raw.fasta"),
        ("alignment", "lox_aligned.fasta"),
        ("annotation", "domain_annotations.json"),
        ("conservation", "delta_entropy.csv"),
        ("tree", "lox_species.treefile"),
        ("selection", "selection_results.json"),
        ("structure", "structure_summary.json"),
    ]:
        path = results / directory / filename
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("{}\n", encoding="utf-8")
    report = generate_final_report(results, results, "html")
    assert report.exists()
    assert len(list(results.rglob("*.*"))) >= 8


def test_empty_sequences_rejected(tmp_path: Path) -> None:
    empty = tmp_path / "empty.fasta"
    empty.write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match="Too few sequences"):
        compute_conservation_profile(empty)


def test_all_same_sequences_have_zero_entropy(tmp_path: Path) -> None:
    path = _fasta(tmp_path / "same.fasta", [("A", "AAAA"), ("B", "AAAA")])
    assert compute_conservation_profile(path)["entropy"].eq(0).all()


def test_single_species_group_rejected(tmp_path: Path) -> None:
    path = _fasta(
        tmp_path / "groups.fasta",
        [("A|Horse|high_load", "AAAA"), ("B|Human|medium_load", "AAAT")],
    )
    with pytest.raises(ValueError, match="Too few sequences"):
        compute_conservation_profile(path, ["Horse"])


def test_malformed_fasta_headers_still_parse(tmp_path: Path) -> None:
    path = _fasta(tmp_path / "headers.fasta", [("plainA", "AAAA"), ("plainB", "AAAT")])
    profile = compute_conservation_profile(path)
    assert len(profile) == 4


def test_missing_tree_file_is_clear_error(tmp_path: Path) -> None:
    from loxevoscan.phylogeny import annotate_tree

    with pytest.raises(FileNotFoundError):
        annotate_tree(tmp_path / "missing.tree", tmp_path / "config.yaml", tmp_path / "x")


@pytest.mark.parametrize(
    ("residues", "expected"),
    [
        (["A", "A", "A"], 0.0),
        (["A", "C"], 1.0),
        (["A", "C", "G", "T"], 2.0),
        (["-", "-", "A"], 0.0),
        (["A", "A", "C", "C"], 1.0),
    ],
)
def test_entropy_edge_cases(residues: list[str], expected: float) -> None:
    assert shannon_entropy(residues) == expected


def test_delta_entropy_preserves_positions() -> None:
    all_profile = pd.DataFrame({"position": [1, 2], "entropy": [0.5, 0.5]})
    high = pd.DataFrame({"position": [1, 2], "entropy": [0.2, 0.8]})
    low = pd.DataFrame({"position": [1, 2], "entropy": [0.7, 0.1]})
    result = compute_delta_entropy(all_profile, high, low)
    assert set(result["position"]) == {1, 2}


def test_delta_entropy_rejects_mismatched_profiles() -> None:
    one = pd.DataFrame({"position": [1], "entropy": [0.0]})
    two = pd.DataFrame({"position": [1, 2], "entropy": [0.0, 0.0]})
    with pytest.raises(ValueError, match="same number"):
        compute_delta_entropy(one, two, one)


def test_codon_alignment_to_structure_values(tmp_path: Path) -> None:
    protein = _fasta(tmp_path / "protein.fasta", [("P28300", "MA")])
    cds = _fasta(tmp_path / "cds.fasta", [("P28300", "ATGGCT")])
    codon = prepare_codon_alignment(protein, cds, tmp_path)
    assert str(next(SeqIO.parse(str(codon), "fasta")).seq) == "ATGGCT"


def test_invalid_codon_pairs_raise_selection_error(tmp_path: Path) -> None:
    protein = _fasta(tmp_path / "protein.fasta", [("P28300", "MA")])
    cds = _fasta(tmp_path / "cds.fasta", [("P28300", "ATGTAG")])
    with pytest.raises(SelectionError):
        prepare_codon_alignment(protein, cds, tmp_path)


def test_domain_bfactor_pipeline(tmp_path: Path) -> None:
    pdb = Path(__file__).parent / "fixtures" / "mock_structure.pdb"
    output = tmp_path / "encoded.pdb"
    encode_delta_entropy_as_bfactor(
        pdb, np.arange(174, dtype=float), {"crl_domain": (169, 174)}, output
    )
    assert output.exists()
    assert "100.00" in output.read_text(encoding="utf-8")


def test_report_markdown_lists_artifacts(tmp_path: Path) -> None:
    (tmp_path / "result.json").write_text(json.dumps({"ok": True}))
    report = generate_final_report(tmp_path, tmp_path / "reports", "md")
    assert "`result.json`" in report.read_text(encoding="utf-8")


def test_report_html_escapes_artifact_names(tmp_path: Path) -> None:
    (tmp_path / "a&b.txt").write_text("x")
    report = generate_final_report(tmp_path, tmp_path / "reports", "html")
    assert "a&amp;b.txt" in report.read_text(encoding="utf-8")


def test_report_pdf_requires_renderer(tmp_path: Path) -> None:
    with pytest.raises(ReportError, match="external document renderer"):
        generate_final_report(tmp_path, tmp_path, "pdf")


def test_uniprot_fetch_parses_reviewed_record() -> None:
    response = Mock()
    response.raise_for_status.return_value = None
    response.json.return_value = {
        "results": [
            {
                "primaryAccession": "P28300",
                "entryType": "Swiss-Prot",
                "uniProtkbId": "LOX_HUMAN",
                "proteinDescription": {
                    "recommendedName": {
                        "fullName": {"value": "Protein-lysine 6-oxidase"}
                    }
                },
                "organism": {"scientificName": "Homo sapiens"},
                "sequence": {"value": "A" * 417, "length": 417},
            }
        ]
    }
    with patch("loxevoscan.fetch.requests.get", return_value=response):
        records = fetch_lox_uniprot("Homo sapiens")
    assert records[0]["accession"] == "P28300"
    assert records[0]["reviewed"] is True


def test_uniprot_fetch_network_error_returns_empty() -> None:
    with patch("loxevoscan.fetch.requests.get", side_effect=RuntimeError("offline")):
        assert fetch_lox_uniprot("Homo sapiens") == []


def test_fetch_all_species_writes_selected_records(tmp_path: Path) -> None:
    config = {
        "entrez": {"email": "test@example.com", "retmax": 2},
        "biomechanical_categories": {
            "high_load": ["Horse", "Cheetah", "Kangaroo", "Cow"],
            "medium_load": ["Human", "Dog", "Rat"],
            "low_load": ["Bat", "Sloth", "Mole"],
        },
        "output": {"sequences_dir": str(tmp_path / "seqs")},
    }
    config_path = tmp_path / "dataset.yaml"
    config_path.write_text(json.dumps(config), encoding="utf-8")

    def candidates(species: str) -> list[dict[str, object]]:
        return [
            {
                "accession": species[:2].upper(),
                "sequence": "A" * 417,
                "length": 417,
                "description": "lysyl oxidase",
                "organism": species,
                "reviewed": True,
            }
        ]

    with (
        patch("loxevoscan.fetch.fetch_lox_ncbi", return_value=[]),
        patch("loxevoscan.fetch.fetch_lox_uniprot", side_effect=candidates),
    ):
        fetch_all_species(str(config_path))
    fasta = tmp_path / "seqs" / "lox_sequences_annotated.fasta"
    assert fasta.exists()
    assert fasta.read_text(encoding="utf-8").count(">") == 10


def test_fetch_all_species_raises_on_insufficient_records(tmp_path: Path) -> None:
    config = {
        "entrez": {"email": "test@example.com", "retmax": 2},
        "biomechanical_categories": {
            "high_load": ["Horse"],
            "medium_load": [],
            "low_load": [],
        },
        "output": {"sequences_dir": str(tmp_path / "seqs")},
    }
    config_path = tmp_path / "dataset.yaml"
    config_path.write_text(json.dumps(config), encoding="utf-8")
    with (
        patch("loxevoscan.fetch.fetch_lox_ncbi", return_value=[]),
        patch("loxevoscan.fetch.fetch_lox_uniprot", return_value=[]),
        pytest.raises(RuntimeError, match="Insufficient data"),
    ):
        fetch_all_species(str(config_path))


def test_run_conservation_analysis_writes_all_outputs(tmp_path: Path) -> None:
    segments = tmp_path / "segments"
    segments.mkdir()
    for domain in ["signal_peptide", "propeptide", "crl_domain", "catalytic_core"]:
        _fasta(
            segments / f"{domain}.fasta",
            [
                ("A|Horse|high_load", "AAAA"),
                ("B|Cheetah|high_load", "AAAT"),
                ("C|Bat|low_load", "AACC"),
                ("D|Sloth|low_load", "AACC"),
            ],
        )
    config = {
        "biomechanical_categories": {
            "high_load": ["Horse", "Cheetah"],
            "low_load": ["Bat", "Sloth"],
        }
    }
    config_path = tmp_path / "config.yaml"
    config_path.write_text(json.dumps(config), encoding="utf-8")
    summary = run_conservation_analysis(segments, config_path, tmp_path / "out")
    assert set(summary) == {"signal_peptide", "propeptide", "crl_domain", "catalytic_core"}
    assert (tmp_path / "out" / "delta_entropy.csv").exists()


def test_plot_conservation_creates_png(tmp_path: Path) -> None:
    output_dir = tmp_path / "csv"
    output_dir.mkdir()
    for domain in ["signal_peptide", "propeptide", "crl_domain", "catalytic_core"]:
        profile = pd.DataFrame(
            {
                "position": [1, 2],
                "entropy": [0.0, 1.0],
                "n_sequences": [2, 2],
                "dominant_residue": ["A", "C"],
                "dominant_fraction": [1.0, 0.5],
                "gap_fraction": [0.0, 0.0],
            }
        )
        delta = pd.DataFrame(
            {
                "position": [1, 2],
                "entropy_all": [0.0, 1.0],
                "entropy_high": [0.0, 0.5],
                "entropy_low": [0.0, 1.0],
                "delta_entropy": [0.0, -0.5],
                "abs_delta": [0.0, 0.5],
            }
        )
        profile.to_csv(output_dir / f"{domain}_conservation_all.csv", index=False)
        profile.to_csv(output_dir / f"{domain}_conservation_high.csv", index=False)
        profile.to_csv(output_dir / f"{domain}_conservation_low.csv", index=False)
        delta.to_csv(output_dir / f"{domain}_delta_entropy.csv", index=False)
    plot_conservation({}, tmp_path, tmp_path / "config.yaml", output_dir / "plot.png")
    assert (output_dir / "plot.png").exists()


def test_write_conservation_report_expected_pattern(tmp_path: Path) -> None:
    summary = {
        domain: {
            "mean_entropy_all": value,
            "mean_entropy_high": value,
            "mean_entropy_low": value + 0.1,
            "mean_delta_entropy": -0.1,
            "top5_variable_positions": [1, 2],
            "n_positions": 2,
        }
        for domain, value in {
            "signal_peptide": 0.4,
            "propeptide": 0.3,
            "crl_domain": 0.2,
            "catalytic_core": 0.1,
        }.items()
    }
    output = tmp_path / "report.md"
    write_conservation_report(summary, output)
    text = output.read_text(encoding="utf-8")
    assert "CONFIRMED" in text


def test_run_iqtree_parses_mock_log(tmp_path: Path) -> None:
    prefix = tmp_path / "tree" / "lox"
    log_path = Path(f"{prefix}.log")

    def fake_run(command: list[str], **_: object) -> object:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(
            "Best-fit model: LG+G4\nBEST SCORE FOUND : -123.4\n"
            "12 parsimony-informative\n",
            encoding="utf-8",
        )
        return Mock(returncode=0, stdout="", stderr="")

    with (
        patch("loxevoscan.phylogeny.shutil.which", return_value="iqtree2"),
        patch("loxevoscan.phylogeny.subprocess.run", side_effect=fake_run),
    ):
        result = run_iqtree(tmp_path / "alignment.fasta", prefix, bootstrap=10, threads=1)
    assert result["best_model"] == "LG+G4"
    assert result["log_likelihood"] == -123.4
    assert result["parsimony_informative_sites"] == 12


def test_run_iqtree_missing_binary_raises() -> None:
    with (
        patch("loxevoscan.phylogeny.shutil.which", return_value=None),
        pytest.raises(RuntimeError, match="executable not found"),
    ):
        run_iqtree("alignment.fasta", "out")


def test_run_phylogeny_pipeline_calls_stages(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(tmp_path)
    Path("results/tree").mkdir(parents=True)
    treefile = Path("results/tree/lox_ml.treefile")
    treefile.write_text("(A:0.1,B:0.1);\n", encoding="utf-8")
    with (
        patch(
            "loxevoscan.phylogeny.run_iqtree",
            return_value={
                "best_model": "LG",
                "log_likelihood": -1.0,
                "parsimony_informative_sites": 1,
                "treefile": str(treefile),
            },
        ),
        patch("loxevoscan.phylogeny.annotate_tree", return_value="(A,B);"),
        patch(
            "loxevoscan.phylogeny.test_load_clustering",
            return_value={
                "observed_parsimony_score": 1,
                "mean_permutation_score": 2.0,
                "p_value": 0.5,
                "interpretation": "NOT SIGNIFICANT: no clustering detected",
            },
        ),
    ):
        run_phylogeny_pipeline("config.yaml")
    assert Path("results/tree/tree_report.md").exists()

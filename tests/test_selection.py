from __future__ import annotations

import json
import subprocess
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
from Bio import SeqIO

from loxevoscan.selection import (
    SelectionError,
    SelectionResults,
    _parse_absrel,
    _parse_busted,
    _parse_fel,
    _parse_fubar,
    interpret_results,
    prepare_codon_alignment,
    run_absrel,
    run_all_selection_analyses,
    run_fel,
    run_fubar,
)

FIXTURES = Path(__file__).parent / "fixtures"


def _mask(start: int, end: int, length: int = 300) -> np.ndarray:
    mask = np.zeros(length, dtype=bool)
    mask[start - 1 : end] = True
    return mask


def _results(**updates: object) -> SelectionResults:
    values = {
        "busted": {"p_value": 1.0},
        "absrel": {},
        "fubar": {"positive_sites": [], "near_bmp1_sites": []},
        "fel": {"positive_sites": [], "strict_positive_sites": []},
        "summary": {"significant_high_load_branches": []},
        "timestamp": "2026-06-08T00:00:00+00:00",
    }
    values.update(updates)
    return SelectionResults(**values)


def _fake_hyphy(fixture: str):
    source = FIXTURES / fixture

    def run(command: list[str], **_: object) -> subprocess.CompletedProcess[str]:
        output = Path(command[command.index("--output") + 1])
        output.write_text(source.read_text(encoding="utf-8"), encoding="utf-8")
        return subprocess.CompletedProcess(command, 0, "done", "")

    return run


def test_parse_busted_output() -> None:
    result = _parse_busted(FIXTURES / "busted_result.json")
    assert result["p_value"] == pytest.approx(0.03)
    assert result["LRT"] == pytest.approx(8.4)
    assert result["omega3"] == pytest.approx(4.8)
    assert result["positive_site_proportion"] == pytest.approx(0.10)


def test_parse_absrel_output() -> None:
    result = _parse_absrel(FIXTURES / "absrel_result.json")
    assert set(result) == {"Horse"}
    assert result["Horse"]["p_value"] == pytest.approx(0.02)
    assert result["Horse"]["LRT"] == pytest.approx(6.1)


def test_parse_fubar_output() -> None:
    result = _parse_fubar(FIXTURES / "fubar_result.json", _mask(1, 300))
    assert [site["codon"] for site in result["positive_sites"]] == [45, 168, 220]
    assert [site["codon"] for site in result["near_bmp1_sites"]] == [168]


def test_parse_fel_output() -> None:
    result = _parse_fel(FIXTURES / "fel_result.json", _mask(1, 300))
    assert [site["codon"] for site in result["positive_sites"]] == [180, 210, 260]
    assert [site["codon"] for site in result["strict_positive_sites"]] == [180, 260]


def test_interpret_scenario_a() -> None:
    results = _results(
        busted={"p_value": 0.01},
        fubar={
            "positive_sites": [{"codon": 168}],
            "near_bmp1_sites": [{"codon": 168}],
        },
    )
    assert interpret_results(results).startswith("Scenario A:")


def test_interpret_scenario_b() -> None:
    results = _results(
        absrel={"Horse": {"p_value": 0.02}},
        fel={"positive_sites": [{"codon": 180}], "strict_positive_sites": []},
        summary={"significant_high_load_branches": ["Horse"]},
    )
    assert interpret_results(results).startswith("Scenario B:")


def test_interpret_scenario_c() -> None:
    assert interpret_results(_results()).startswith("Scenario C:")


def test_selection_error_no_hyphy(tmp_path: Path) -> None:
    alignment = tmp_path / "codon.fasta"
    tree = tmp_path / "tree.nwk"
    alignment.write_text(">A\nATG\n", encoding="utf-8")
    tree.write_text("(A:0.1);\n", encoding="utf-8")
    with patch("loxevoscan.selection.shutil.which", return_value=None):
        with pytest.raises(SelectionError, match="not found in PATH"):
            run_absrel(alignment, tree, tmp_path)


def test_codon_alignment_validates_reading_frame(tmp_path: Path) -> None:
    protein = tmp_path / "protein.fasta"
    cds = tmp_path / "cds.fasta"
    protein.write_text(">valid\nM-A\n>stopped\nMRA\n", encoding="utf-8")
    cds.write_text(">valid\nATGGCT\n>stopped\nATGTAGGCT\n", encoding="utf-8")

    output = prepare_codon_alignment(protein, cds, tmp_path)
    records = list(SeqIO.parse(str(output), "fasta"))
    assert [record.id for record in records] == ["valid"]
    assert str(records[0].seq) == "ATG---GCT"


def test_run_all_orchestrator_calls_all_methods(tmp_path: Path) -> None:
    protein = tmp_path / "protein.fasta"
    cds = tmp_path / "cds.fasta"
    tree = tmp_path / "tree.nwk"
    protein.write_text(">Horse\nMA\n>Human\nMA\n", encoding="utf-8")
    cds.write_text(">Horse\nATGGCT\n>Human\nATGGCT\n", encoding="utf-8")
    tree.write_text("(Horse:0.1,Human:0.1);\n", encoding="utf-8")

    def fake_run(command: list[str], **_: object) -> subprocess.CompletedProcess[str]:
        analysis = command[1]
        fixture = {
            "busted": "busted_result.json",
            "absrel": "absrel_result.json",
            "fubar": "fubar_result.json",
            "fel": "fel_result.json",
        }[analysis]
        output = Path(command[command.index("--output") + 1])
        output.write_text((FIXTURES / fixture).read_text(encoding="utf-8"), encoding="utf-8")
        return subprocess.CompletedProcess(command, 0, "", "")

    metadata = {
        "Horse": {"organism": "Horse", "category": "high_load"},
        "Human": {"organism": "Human", "category": "medium_load"},
    }
    with (
        patch("loxevoscan.selection.shutil.which", return_value="hyphy"),
        patch("loxevoscan.selection.subprocess.run", side_effect=fake_run) as mocked,
    ):
        result = run_all_selection_analyses(
            protein,
            cds,
            tree,
            {"propeptide": (1, 2), "crl_domain": (1, 2)},
            metadata,
            tmp_path,
        )

    assert mocked.call_count == 4
    assert result.busted["p_value"] == pytest.approx(0.03)
    assert (tmp_path / "selection" / "selection_summary.json").exists()
    summary = json.loads(
        (tmp_path / "selection" / "selection_summary.json").read_text(encoding="utf-8")
    )
    assert summary["summary"]["significant_high_load_branches"] == ["Horse"]


def test_domain_mask_applied_to_fubar(tmp_path: Path) -> None:
    alignment = tmp_path / "codon.fasta"
    tree = tmp_path / "tree.nwk"
    alignment.write_text(">A\nATG\n", encoding="utf-8")
    tree.write_text("(A:0.1);\n", encoding="utf-8")
    with (
        patch("loxevoscan.selection.shutil.which", return_value="hyphy"),
        patch(
            "loxevoscan.selection.subprocess.run",
            side_effect=_fake_hyphy("fubar_result.json"),
        ),
    ):
        result = run_fubar(alignment, tree, tmp_path, _mask(22, 168))
    assert [site["codon"] for site in result["positive_sites"]] == [45, 168]


def test_domain_mask_applied_to_fel(tmp_path: Path) -> None:
    alignment = tmp_path / "codon.fasta"
    tree = tmp_path / "tree.nwk"
    alignment.write_text(">A\nATG\n", encoding="utf-8")
    tree.write_text("(A:0.1);\n", encoding="utf-8")
    with (
        patch("loxevoscan.selection.shutil.which", return_value="hyphy"),
        patch(
            "loxevoscan.selection.subprocess.run",
            side_effect=_fake_hyphy("fel_result.json"),
        ),
    ):
        result = run_fel(alignment, tree, tmp_path, _mask(169, 250))
    assert [site["codon"] for site in result["positive_sites"]] == [180, 210]

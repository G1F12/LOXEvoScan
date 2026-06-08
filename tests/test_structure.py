from __future__ import annotations

from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np
import pytest
import requests

from loxevoscan.selection import SelectionResults
from loxevoscan.structure import (
    analyze_site_exposure,
    download_alphafold_structures,
    encode_bfactor,
    encode_delta_entropy_as_bfactor,
    encode_selection_pvalue_as_bfactor,
    generate_pymol_script,
    generate_structure_report,
)

FIXTURE = Path(__file__).parent / "fixtures" / "mock_structure.pdb"
SPECIES = {
    "Q9TTS3": "horse",
    "A0A5F8BQI3": "kangaroo",
    "A0A337RZ37": "cheetah",
    "P28300": "human",
    "A0A2Y9PTV6": "bat",
    "A0A6P7TGC3": "sloth",
}


def _bfactors(path: Path) -> list[float]:
    return [
        float(line[60:66])
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.startswith("ATOM  ")
    ]


def _selection_results() -> SelectionResults:
    return SelectionResults(
        busted={"p_value": 0.02},
        absrel={},
        fubar={
            "positive_sites": [
                {"codon": 168, "posterior_probability": 0.98},
            ]
        },
        fel={
            "positive_sites": [{"codon": 180, "p_value": 0.03}],
            "strict_positive_sites": [{"codon": 180, "p_value": 0.03}],
        },
        summary={},
        timestamp="2026-06-08T00:00:00+00:00",
    )


def test_encode_bfactor_replaces_values(tmp_path: Path) -> None:
    output = tmp_path / "encoded.pdb"
    values = np.arange(1, 175, dtype=float)
    encode_bfactor(FIXTURE, values, output)
    assert _bfactors(output)[0] != 50.0
    assert _bfactors(output)[-1] == pytest.approx(100.0)
    original = FIXTURE.read_text(encoding="utf-8").splitlines()[0]
    encoded = output.read_text(encoding="utf-8").splitlines()[0]
    assert encoded[:60] == original[:60]
    assert encoded[66:] == original[66:]


def test_encode_bfactor_normalizes_to_100(tmp_path: Path) -> None:
    output = tmp_path / "encoded.pdb"
    values = np.zeros(174)
    values[164:174] = np.arange(10)
    encode_bfactor(FIXTURE, values, output)
    bfactors = _bfactors(output)
    assert min(bfactors) >= 0.0
    assert max(bfactors) == pytest.approx(100.0)


def test_encode_outside_domains_set_to_zero(tmp_path: Path) -> None:
    output = tmp_path / "domains.pdb"
    values = np.arange(1, 175, dtype=float)
    encode_delta_entropy_as_bfactor(
        FIXTURE,
        values,
        {"propeptide": (166, 168)},
        output,
    )
    by_residue = dict(zip(range(165, 175), _bfactors(output)))
    assert by_residue[165] == 0.0
    assert by_residue[166] == 0.0
    assert by_residue[168] == 100.0
    assert by_residue[169] == 0.0


def test_encode_pvalue_log_transform(tmp_path: Path) -> None:
    output = tmp_path / "pvalues.pdb"
    encode_selection_pvalue_as_bfactor(
        FIXTURE,
        {165: 0.1, 166: 0.01, 167: 0.00001},
        output,
    )
    by_residue = dict(zip(range(165, 175), _bfactors(output)))
    assert by_residue[165] == pytest.approx(33.33, abs=0.01)
    assert by_residue[166] == pytest.approx(66.67, abs=0.01)
    assert by_residue[167] == pytest.approx(100.0)
    assert by_residue[168] == pytest.approx(0.0)


def test_download_handles_404(tmp_path: Path) -> None:
    response = Mock(status_code=404)
    with patch("loxevoscan.structure.requests.get", return_value=response):
        result = download_alphafold_structures(["MISSING"], tmp_path)
    assert result["MISSING"] is None


def test_download_retries_on_network_error(tmp_path: Path) -> None:
    response = Mock(status_code=200, content=b"ATOM\n")
    response.raise_for_status.return_value = None
    failures = [
        requests.ConnectionError("first"),
        requests.Timeout("second"),
        response,
    ]
    with (
        patch("loxevoscan.structure.requests.get", side_effect=failures) as mocked,
        patch("loxevoscan.structure.time.sleep"),
    ):
        result = download_alphafold_structures(["P28300"], tmp_path)
    assert mocked.call_count == 3
    assert result["P28300"] == tmp_path / "P28300.pdb"
    assert (tmp_path / "P28300.pdb").read_bytes() == b"ATOM\n"


def test_generate_pymol_script_contains_key_commands(tmp_path: Path) -> None:
    script = generate_pymol_script({"P28300": FIXTURE}, tmp_path)
    text = script.read_text(encoding="utf-8")
    assert "spectrum b" in text
    assert "ray 1200, 900" in text
    assert "png " in text
    assert "select bmp1_site" in text
    assert "resi 165-170" in text


def test_analyze_site_exposure_identifies_surface() -> None:
    result = analyze_site_exposure(FIXTURE, [168, 174])
    assert result[168]["exposed"] is True
    assert result[168]["neighbor_count"] == 4
    assert result[168]["distance_to_168"] == pytest.approx(0.0)
    assert result[174]["exposed"] is True
    assert result[174]["distance_to_168"] == pytest.approx(22.8)


def test_generate_structure_report_returns_summary(tmp_path: Path) -> None:
    encoded = tmp_path / "encoded.pdb"
    encoded.write_text(FIXTURE.read_text(encoding="utf-8"), encoding="utf-8")
    script = tmp_path / "mapping.pml"
    script.write_text("ray 1200, 900\n", encoding="utf-8")
    with (
        patch(
            "loxevoscan.structure.encode_delta_entropy_as_bfactor",
            return_value=encoded,
        ),
        patch(
            "loxevoscan.structure.encode_selection_pvalue_as_bfactor",
            return_value=encoded,
        ),
        patch("loxevoscan.structure.generate_pymol_script", return_value=script),
        patch(
            "loxevoscan.structure.analyze_site_exposure",
            return_value={
                168: {
                    "exposed": True,
                    "neighbor_count": 3,
                    "distance_to_168": 0.0,
                },
                180: {
                    "exposed": False,
                    "neighbor_count": 18,
                    "distance_to_168": 12.0,
                },
            },
        ),
    ):
        summary = generate_structure_report(
            {"P28300": FIXTURE},
            np.arange(250, dtype=float),
            _selection_results(),
            {"propeptide": (22, 168), "crl_domain": (169, 250)},
            tmp_path,
        )
    assert "selected_propeptide_sites_surface_exposed" in summary
    assert "top5_selected_site_distances_to_168" in summary
    assert "selected_crl_interface_sites" in summary
    assert summary["selected_crl_interface_sites"] == [180]


def test_pml_script_includes_all_species(tmp_path: Path) -> None:
    paths = {identifier: FIXTURE for identifier in SPECIES}
    text = generate_pymol_script(paths, tmp_path).read_text(encoding="utf-8")
    for identifier, species in SPECIES.items():
        assert identifier in text
        assert f"{species}_LOX" in text

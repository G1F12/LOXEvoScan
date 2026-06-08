from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import Mock, patch

import pandas as pd
import pytest
import yaml
from click.testing import CliRunner

from loxevoscan.cli import cli


@pytest.fixture
def runner() -> CliRunner:
    return CliRunner()


@pytest.fixture
def config_file(tmp_path: Path) -> Path:
    config = {
        "entrez": {"email": "test@example.com", "retmax": 3},
        "reference": {
            "domains": {
                "propeptide": [1, 2],
                "crl_domain": [3, 4],
                "catalytic_core": [5, 6],
            }
        },
        "biomechanical_categories": {
            "high_load": ["Horse", "Cheetah"],
            "medium_load": ["Human", "Dog"],
            "low_load": ["Bat", "Sloth"],
        },
        "species": [
            {"name": "Horse", "uniprot_id": "Horse", "category": "high_load"},
            {"name": "Human", "uniprot_id": "Human", "category": "medium_load"},
        ],
        "output": {},
    }
    path = tmp_path / "dataset.yaml"
    path.write_text(yaml.safe_dump(config), encoding="utf-8")
    return path


def _base(config_file: Path, output: Path) -> list[str]:
    return ["--config", str(config_file), "--output-dir", str(output)]


@pytest.mark.parametrize(
    "command",
    [
        "fetch",
        "align",
        "annotate",
        "conservation",
        "build-tree",
        "selection",
        "structure",
        "report",
        "run-all",
    ],
)
def test_help_text_present_on_all_commands(runner: CliRunner, command: str) -> None:
    result = runner.invoke(cli, [command, "--help"])
    assert result.exit_code == 0
    assert "Options:" in result.output


def test_fetch_valid_args(runner: CliRunner, config_file: Path, tmp_path: Path) -> None:
    output = tmp_path / "results"

    def fake_fetch(config_path: str) -> None:
        config = yaml.safe_load(Path(config_path).read_text(encoding="utf-8"))
        directory = Path(config["output"]["sequences_dir"])
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "lox_sequences_annotated.fasta").write_text(">A\nAAAA\n")

    with patch("loxevoscan.cli.fetch_module.fetch_all_species", side_effect=fake_fetch) as mocked:
        result = runner.invoke(
            cli, _base(config_file, output) + ["fetch", "--email", "a@b.com"]
        )
    assert result.exit_code == 0
    mocked.assert_called_once()
    assert (output / "data/sequences/lox_sequences_raw.fasta").exists()


def test_align_valid_args(runner: CliRunner, config_file: Path, tmp_path: Path) -> None:
    source = tmp_path / "input.fasta"
    source.write_text(">A\nAAAA\n", encoding="utf-8")
    with (
        patch("loxevoscan.cli.align_module.run_mafft") as mafft,
        patch("loxevoscan.cli.align_module.qc_alignment") as qc,
    ):
        result = runner.invoke(
            cli, _base(config_file, tmp_path / "out") + ["align", "--input", str(source)]
        )
    assert result.exit_code == 0
    mafft.assert_called_once()
    qc.assert_called_once()


def test_annotate_valid_args(runner: CliRunner, config_file: Path, tmp_path: Path) -> None:
    alignment = tmp_path / "aligned.fasta"
    alignment.write_text(">P28300\nAAAAAA\n", encoding="utf-8")
    with (
        patch(
            "loxevoscan.cli.align_module.find_reference_position",
            return_value={index: index for index in range(1, 7)},
        ),
        patch("loxevoscan.cli.align_module.extract_domain_segment", return_value=2),
    ):
        result = runner.invoke(
            cli,
            _base(config_file, tmp_path / "out")
            + ["annotate", "--aligned-fasta", str(alignment)],
        )
    assert result.exit_code == 0
    assert (tmp_path / "out/annotation/domain_annotations.json").exists()


def test_conservation_valid_args(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    alignment = tmp_path / "aligned.fasta"
    alignment.write_text(">A\nAAAA\n", encoding="utf-8")
    annotations = tmp_path / "annotations.json"
    annotations.write_text(
        json.dumps({"propeptide": {"alignment_start": 1, "alignment_end": 2}})
    )
    profile = pd.DataFrame(
        {
            "position": [1, 2],
            "entropy": [0.0, 1.0],
            "n_sequences": [2, 2],
            "dominant_residue": ["A", "A"],
            "dominant_fraction": [1.0, 0.5],
            "gap_fraction": [0.0, 0.0],
        }
    )
    delta = pd.DataFrame(
        {
            "position": [1, 2],
            "entropy_all": [0.0, 1.0],
            "entropy_high": [0.0, 1.0],
            "entropy_low": [0.0, 0.0],
            "delta_entropy": [0.0, 1.0],
            "abs_delta": [0.0, 1.0],
        }
    )
    with (
        patch(
            "loxevoscan.cli.conservation_module.compute_conservation_profile",
            return_value=profile,
        ),
        patch(
            "loxevoscan.cli.conservation_module.compute_delta_entropy",
            return_value=delta,
        ),
    ):
        result = runner.invoke(
            cli,
            _base(config_file, tmp_path / "out")
            + [
                "conservation",
                "--aligned-fasta",
                str(alignment),
                "--annotations",
                str(annotations),
            ],
        )
    assert result.exit_code == 0
    assert (tmp_path / "out/conservation/entropy_profiles.csv").exists()
    assert (tmp_path / "out/conservation/delta_entropy.csv").exists()


def test_build_tree_valid_args(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    alignment = tmp_path / "aligned.fasta"
    alignment.write_text(">A\nAAAA\n", encoding="utf-8")
    with patch("loxevoscan.cli.phylogeny_module.run_iqtree") as mocked:
        result = runner.invoke(
            cli,
            _base(config_file, tmp_path / "out")
            + ["build-tree", "--aligned-fasta", str(alignment)],
        )
    assert result.exit_code == 0
    mocked.assert_called_once()


def test_selection_valid_args(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    codon = tmp_path / "codon.fasta"
    tree = tmp_path / "tree.nwk"
    codon.write_text(">Horse\nATGGCTATGGCTATGGCT\n", encoding="utf-8")
    tree.write_text("(Horse:0.1,Human:0.1);\n", encoding="utf-8")
    patches = [
        patch("loxevoscan.cli.selection_module.run_busted", return_value={}),
        patch("loxevoscan.cli.selection_module.run_absrel", return_value={}),
        patch("loxevoscan.cli.selection_module.run_fubar", return_value={}),
        patch("loxevoscan.cli.selection_module.run_fel", return_value={}),
    ]
    with patches[0] as busted, patches[1], patches[2], patches[3]:
        result = runner.invoke(
            cli,
            _base(config_file, tmp_path / "out")
            + ["selection", "--codon-fasta", str(codon), "--tree", str(tree)],
        )
    assert result.exit_code == 0
    busted.assert_called_once()
    assert (tmp_path / "out/selection/selection_results.json").exists()


def test_structure_valid_args(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    delta = tmp_path / "delta.csv"
    selection = tmp_path / "selection.json"
    pd.DataFrame({"delta_entropy": [0.1, -0.2]}).to_csv(delta, index=False)
    selection.write_text(json.dumps({}), encoding="utf-8")
    with (
        patch(
            "loxevoscan.cli.structure_module.download_alphafold_structures",
            return_value={"P28300": tmp_path / "human.pdb"},
        ),
        patch(
            "loxevoscan.cli.structure_module.generate_structure_report",
            return_value={"pymol_script": "mapping.pml"},
        ),
    ):
        result = runner.invoke(
            cli,
            _base(config_file, tmp_path / "out")
            + [
                "structure",
                "--delta-entropy",
                str(delta),
                "--selection-results",
                str(selection),
                "--species",
                "P28300",
            ],
        )
    assert result.exit_code == 0
    assert (tmp_path / "out/structure/structure_summary.json").exists()


def test_report_valid_args(runner: CliRunner, config_file: Path, tmp_path: Path) -> None:
    with patch("loxevoscan.cli.report_module.generate_final_report") as mocked:
        result = runner.invoke(
            cli,
            _base(config_file, tmp_path / "out")
            + ["report", "--results-dir", str(tmp_path), "--format", "html"],
        )
    assert result.exit_code == 0
    mocked.assert_called_once()


def test_run_all_calls_all_stages(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    with patch("loxevoscan.cli._invoke_stage") as mocked:
        result = runner.invoke(
            cli,
            _base(config_file, tmp_path / "out")
            + ["run-all", "--email", "test@example.com"],
        )
    assert result.exit_code == 0
    assert mocked.call_count == 8


def test_run_all_skip_steps_respected(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    with patch("loxevoscan.cli._invoke_stage") as mocked:
        result = runner.invoke(
            cli,
            _base(config_file, tmp_path / "out")
            + [
                "run-all",
                "--email",
                "test@example.com",
                "--skip-steps",
                "selection,structure",
            ],
        )
    assert result.exit_code == 0
    assert mocked.call_count == 6


def test_pipeline_state_saved_on_failure(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    output = tmp_path / "out"
    mocked = Mock(side_effect=[None, RuntimeError("failed")])
    with patch("loxevoscan.cli._invoke_stage", mocked):
        result = runner.invoke(
            cli, _base(config_file, output) + ["run-all", "--email", "test@example.com"]
        )
    assert result.exit_code == 1
    state = json.loads((output / ".pipeline_state.json").read_text(encoding="utf-8"))
    assert state["completed"] == ["fetch"]
    assert state["failed"] == "align"


def test_pipeline_state_allows_resume(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    output = tmp_path / "out"
    output.mkdir()
    (output / ".pipeline_state.json").write_text(
        json.dumps({"completed": ["fetch", "align"], "failed": "annotate"})
    )
    with patch("loxevoscan.cli._invoke_stage") as mocked:
        result = runner.invoke(
            cli, _base(config_file, output) + ["run-all", "--email", "test@example.com"]
        )
    assert result.exit_code == 0
    assert mocked.call_count == 6


@pytest.mark.parametrize("email", ["invalid", "a@", "@example.com", "a b@example.com"])
def test_invalid_email_rejected(
    runner: CliRunner, config_file: Path, tmp_path: Path, email: str
) -> None:
    result = runner.invoke(
        cli,
        _base(config_file, tmp_path / "out") + ["fetch", "--email", email],
    )
    assert result.exit_code == 2


def test_output_dir_created_if_missing(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    output = tmp_path / "missing"
    with patch("loxevoscan.cli.report_module.generate_final_report"):
        result = runner.invoke(
            cli,
            _base(config_file, output)
            + ["report", "--results-dir", str(tmp_path)],
        )
    assert result.exit_code == 0
    assert output.exists()


def test_error_exit_code_1_on_failure(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    with patch(
        "loxevoscan.cli.report_module.generate_final_report",
        side_effect=RuntimeError("broken"),
    ):
        result = runner.invoke(
            cli,
            _base(config_file, tmp_path / "out")
            + ["report", "--results-dir", str(tmp_path)],
        )
    assert result.exit_code == 1
    assert "ERROR: broken" in result.output


def test_success_exit_code_0(runner: CliRunner, config_file: Path, tmp_path: Path) -> None:
    with patch("loxevoscan.cli.report_module.generate_final_report"):
        result = runner.invoke(
            cli,
            _base(config_file, tmp_path / "out")
            + ["report", "--results-dir", str(tmp_path)],
        )
    assert result.exit_code == 0
    assert "OK: report completed" in result.output


@pytest.mark.parametrize("level", ["DEBUG", "INFO", "WARNING", "ERROR"])
def test_log_levels_accepted(
    runner: CliRunner, config_file: Path, tmp_path: Path, level: str
) -> None:
    result = runner.invoke(
        cli, _base(config_file, tmp_path / level) + ["--log-level", level, "--help"]
    )
    assert result.exit_code == 0


def test_unknown_selection_analysis_rejected(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    codon = tmp_path / "codon.fasta"
    tree = tmp_path / "tree.nwk"
    codon.write_text(">A\nATG\n")
    tree.write_text("(A);\n")
    result = runner.invoke(
        cli,
        _base(config_file, tmp_path / "out")
        + [
            "selection",
            "--codon-fasta",
            str(codon),
            "--tree",
            str(tree),
            "--analyses",
            "unknown",
        ],
    )
    assert result.exit_code == 1


def test_clustal_reports_unsupported(
    runner: CliRunner, config_file: Path, tmp_path: Path
) -> None:
    source = tmp_path / "input.fasta"
    source.write_text(">A\nAAAA\n")
    result = runner.invoke(
        cli,
        _base(config_file, tmp_path / "out")
        + ["align", "--input", str(source), "--method", "clustal"],
    )
    assert result.exit_code == 1

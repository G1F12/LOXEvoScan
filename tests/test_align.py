import pytest

from loxevoscan.align import extract_domain_segment, find_reference_position, qc_alignment
from loxevoscan.annotate import validate_domain_extraction


def _write_fasta(path, records):
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n{sequence}\n")


def test_qc_rejects_high_gap_sequences(tmp_path):
    input_fasta = tmp_path / "input.fasta"
    output_fasta = tmp_path / "qc.fasta"
    records = [("P28300|Homo sapiens|medium_load|len=417", "AAAAAAAAAA")]
    records.extend((f"SEQ{i}|Species {i}|medium_load|len=10", "AAAAAAAAAA") for i in range(7))
    records.append(("BAD1|Gap species|low_load|len=10", "AAAA------"))
    _write_fasta(input_fasta, records)

    result = qc_alignment(input_fasta, output_fasta, max_gap_fraction=0.30)

    assert result["passed"] == 8
    assert result["rejected"] == 1
    assert result["rejected_ids"] == ["BAD1"]


def test_qc_always_keeps_reference(tmp_path):
    input_fasta = tmp_path / "input.fasta"
    output_fasta = tmp_path / "qc.fasta"
    records = [("P28300|Homo sapiens|medium_load|len=10", "AAAA---AAA")]
    records.extend((f"SEQ{i}|Species {i}|medium_load|len=10", "AAAAAAAAAA") for i in range(7))
    _write_fasta(input_fasta, records)

    result = qc_alignment(input_fasta, output_fasta, max_gap_fraction=0.30)

    assert result["passed"] == 8
    assert "P28300" not in result["rejected_ids"]


def test_qc_raises_on_too_few_sequences(tmp_path):
    input_fasta = tmp_path / "input.fasta"
    output_fasta = tmp_path / "qc.fasta"
    records = [("P28300|Homo sapiens|medium_load|len=10", "AAAAAAAAAA")]
    records.extend((f"SEQ{i}|Species {i}|medium_load|len=10", "AAAAAAAAAA") for i in range(4))
    _write_fasta(input_fasta, records)

    with pytest.raises(RuntimeError):
        qc_alignment(input_fasta, output_fasta)


def test_find_reference_position_basic(tmp_path):
    alignment = tmp_path / "msa.fasta"
    _write_fasta(
        alignment,
        [
            ("P28300|Homo sapiens|medium_load|len=8", "A-BC-DEFGH"),
            ("SEQ1|Species one|medium_load|len=10", "AACCDD-EGH"),
        ],
    )

    position_map = find_reference_position(alignment)

    assert position_map == {1: 1, 2: 3, 3: 4, 4: 6, 5: 7, 6: 8, 7: 9, 8: 10}


def test_extract_domain_segment_correct_columns(tmp_path):
    alignment = tmp_path / "msa.fasta"
    output = tmp_path / "domain.fasta"
    _write_fasta(
        alignment,
        [
            ("P28300|Homo sapiens|medium_load|len=8", "A-BC-DEFGH"),
            ("SEQ1|Species one|medium_load|len=10", "AACCDD-EGH"),
        ],
    )
    position_map = find_reference_position(alignment)

    n_cols = extract_domain_segment(alignment, "test_domain", 2, 4, position_map, output)
    content = output.read_text(encoding="utf-8")

    assert n_cols == 4
    assert "BC-D" in content
    assert "CCDD" in content


def test_validate_domain_lengths_pass(tmp_path):
    _write_domain_segments(tmp_path, propeptide_len=147)

    assert validate_domain_extraction(tmp_path) is True


def test_validate_domain_lengths_fail(tmp_path):
    _write_domain_segments(tmp_path, propeptide_len=50)

    assert validate_domain_extraction(tmp_path) is False


def _write_domain_segments(segments_dir, propeptide_len):
    lengths = {
        "signal_peptide": 21,
        "propeptide": propeptide_len,
        "crl_domain": 82,
        "catalytic_core": 167,
    }
    for domain, length in lengths.items():
        _write_fasta(
            segments_dir / f"{domain}.fasta",
            [
                ("P28300|Homo sapiens|medium_load|len=417", "A" * length),
                ("SEQ1|Species one|medium_load|len=417", "A" * length),
            ],
        )

from loxevoscan.fetch import build_fasta_header, select_best_sequence, validate_sequence


def _make_seq(length: int, description: str = "lysyl oxidase", reviewed: bool = False):
    return {
        "accession": "P28300",
        "sequence": "A" * length,
        "length": length,
        "description": description,
        "organism": "Homo sapiens",
        "reviewed": reviewed,
    }


def test_validate_sequence_rejects_too_short():
    assert validate_sequence(_make_seq(250)) == (False, "length_fail")


def test_validate_sequence_rejects_too_long():
    assert validate_sequence(_make_seq(550)) == (False, "length_fail")


def test_validate_sequence_rejects_paralogue():
    assert validate_sequence(_make_seq(417, description="LOXL2 protein")) == (
        False,
        "paralogue_fail",
    )


def test_validate_sequence_rejects_wrong_keyword():
    assert validate_sequence(_make_seq(417, description="collagen alpha")) == (
        False,
        "keyword_fail",
    )


def test_validate_sequence_rejects_invalid_chars():
    bad = _make_seq(417)
    bad["sequence"] = "A" * 200 + "B" + "A" * 100 + "Z" + "A" * 50 + "J" + "A" * 65
    bad["length"] = len(bad["sequence"])
    assert validate_sequence(bad) == (False, "invalid_chars")


def test_validate_sequence_accepts_valid():
    assert validate_sequence(_make_seq(417)) == (True, "ok")


def test_select_best_prefers_reviewed():
    reviewed = _make_seq(417, reviewed=True)
    trembl = _make_seq(417, reviewed=False)
    assert select_best_sequence([trembl, reviewed]) == reviewed


def test_select_best_prefers_closest_to_417():
    a = _make_seq(380, reviewed=False)
    b = _make_seq(410, reviewed=False)
    assert select_best_sequence([a, b]) == b


def test_select_best_returns_none_on_empty():
    assert select_best_sequence([]) is None


def test_build_fasta_header_format():
    header = build_fasta_header(_make_seq(417), "medium_load")
    assert header == ">P28300|Homo sapiens|medium_load|len=417"

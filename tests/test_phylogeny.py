from Bio import Phylo

from loxevoscan.phylogeny import (
    _category_lookup,
    _leaf_state,
    _parsimony_score,
    annotate_tree,
    write_tree_report,
)
from loxevoscan.phylogeny import (
    test_load_clustering as run_clustering_test,
)


def _write_config(path):
    path.write_text(
        """
biomechanical_categories:
  high_load:
    - "High one"
    - "High two"
    - "High three"
    - "High four"
  medium_load:
    - "Medium one"
  low_load:
    - "Low one"
    - "Low two"
    - "Low three"
    - "Low four"
    - "Low five"
    - "Low six"
    - "Low seven"
    - "Low eight"
""".strip()
        + "\n",
        encoding="utf-8",
    )


def _write_tree(path, newick):
    path.write_text(newick + "\n", encoding="utf-8")


def test_annotate_tree_adds_high_tag(tmp_path):
    config = tmp_path / "config.yaml"
    tree = tmp_path / "tree.nwk"
    output = tmp_path / "annotated.nwk"
    _write_config(config)
    _write_tree(tree, "('A1|High one|high_load|len=10':0.1,'A2|Low one|low_load|len=10':0.1);")

    annotated = annotate_tree(tree, config, output)

    assert "_{HIGH}" in annotated


def test_annotate_tree_adds_low_tag(tmp_path):
    config = tmp_path / "config.yaml"
    tree = tmp_path / "tree.nwk"
    output = tmp_path / "annotated.nwk"
    _write_config(config)
    _write_tree(tree, "('A1|Low one|low_load|len=10':0.1,'A2|Medium one|medium_load|len=10':0.1);")

    annotated = annotate_tree(tree, config, output)

    assert "_{LOW}" in annotated


def test_annotate_tree_unknown_species(tmp_path):
    config = tmp_path / "config.yaml"
    tree = tmp_path / "tree.nwk"
    output = tmp_path / "annotated.nwk"
    _write_config(config)
    _write_tree(tree, "('A1|Unknown species|unknown|len=10':0.1,'A2|Low one|low_load|len=10':0.1);")

    annotated = annotate_tree(tree, config, output)

    assert "_{UNK}" in annotated


def test_clustering_significant(tmp_path):
    config = tmp_path / "config.yaml"
    tree = tmp_path / "tree.nwk"
    _write_config(config)
    _write_tree(
        tree,
        "(((H1|High_one|high_load|len=10,H2|High_two|high_load|len=10),"
        "(H3|High_three|high_load|len=10,H4|High_four|high_load|len=10)),"
        "(((L1|Low_one|low_load|len=10,L2|Low_two|low_load|len=10),"
        "(L3|Low_three|low_load|len=10,L4|Low_four|low_load|len=10)),"
        "((L5|Low_five|low_load|len=10,L6|Low_six|low_load|len=10),"
        "(L7|Low_seven|low_load|len=10,L8|Low_eight|low_load|len=10))));",
    )

    result = run_clustering_test(tree, config)

    assert result["p_value"] < 0.05


def test_clustering_not_significant(tmp_path):
    config = tmp_path / "config.yaml"
    tree = tmp_path / "tree.nwk"
    _write_config(config)
    _write_tree(
        tree,
        "(((H1|High_one|high_load|len=10,L1|Low_one|low_load|len=10),"
        "(H2|High_two|high_load|len=10,L2|Low_two|low_load|len=10)),"
        "((H3|High_three|high_load|len=10,L3|Low_three|low_load|len=10),"
        "(H4|High_four|high_load|len=10,"
        "((L4|Low_four|low_load|len=10,L5|Low_five|low_load|len=10),"
        "((L6|Low_six|low_load|len=10,L7|Low_seven|low_load|len=10),"
        "L8|Low_eight|low_load|len=10)))));",
    )

    result = run_clustering_test(tree, config)

    assert result["p_value"] >= 0.05


def test_parsimony_score_monophyletic(tmp_path):
    config = tmp_path / "config.yaml"
    tree_path = tmp_path / "tree.nwk"
    _write_config(config)
    _write_tree(
        tree_path,
        "((H1|High_one|high_load|len=10,H2|High_two|high_load|len=10),"
        "(L1|Low_one|low_load|len=10,L2|Low_two|low_load|len=10));",
    )
    tree = Phylo.read(tree_path, "newick")
    lookup = _category_lookup(config)
    states = {leaf.name: _leaf_state(leaf.name, lookup) for leaf in tree.get_terminals()}

    assert _parsimony_score(tree, states) == 1


def test_tree_report_contains_model(tmp_path):
    output = tmp_path / "report.md"
    iqtree_result = {
        "best_model": "LG+G4",
        "log_likelihood": -123.45,
        "parsimony_informative_sites": 42,
        "treefile": "results/tree/lox_ml.treefile",
        "contree": "results/tree/lox_ml.contree",
    }
    clustering_result = {
        "observed_parsimony_score": 2,
        "mean_permutation_score": 3.5,
        "p_value": 0.2,
        "n_permutations": 999,
        "interpretation": "NOT SIGNIFICANT: no clustering detected (p >= 0.10)",
    }

    write_tree_report(iqtree_result, clustering_result, "unused.yaml", output)

    assert "LG+G4" in output.read_text(encoding="utf-8")

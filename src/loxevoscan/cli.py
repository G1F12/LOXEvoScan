"""Command-line interface for LOXEvoScan."""

import click


def _not_implemented() -> None:
    click.echo("Not yet implemented")


@click.group()
def main() -> None:
    """Run the LOXEvoScan comparative molecular evolution pipeline."""


@main.command("fetch-sequences")
@click.option("--config", required=True, type=click.Path())
@click.option("--out", required=True, type=click.Path())
def fetch_sequences(config: str, out: str) -> None:
    """Fetch and filter LOX protein sequences using the dataset configuration."""
    _not_implemented()


@main.command()
@click.option("--input", "input_path", required=True, type=click.Path())
@click.option("--out", required=True, type=click.Path())
def align(input_path: str, out: str) -> None:
    """Build a multiple sequence alignment from retrieved LOX sequences."""
    _not_implemented()


@main.command("annotate-domains")
@click.option("--alignment", required=True, type=click.Path())
def annotate_domains(alignment: str) -> None:
    """Annotate LOX functional domains in a multiple sequence alignment."""
    _not_implemented()


@main.command()
@click.option("--segments", required=True, type=click.Path())
@click.option("--out", required=True, type=click.Path())
def conservation(segments: str, out: str) -> None:
    """Calculate residue conservation statistics for annotated LOX segments."""
    _not_implemented()


@main.command("build-tree")
@click.option("--alignment", required=True, type=click.Path())
@click.option("--out", required=True, type=click.Path())
def build_tree(alignment: str, out: str) -> None:
    """Infer a phylogenetic tree from the LOX multiple sequence alignment."""
    _not_implemented()


@main.command()
@click.option("--tree", required=True, type=click.Path())
@click.option("--segments", required=True, type=click.Path())
@click.option("--out", required=True, type=click.Path())
def selection(tree: str, segments: str, out: str) -> None:
    """Test annotated LOX segments for lineage- and site-specific selection."""
    _not_implemented()


@main.command("map-structure")
@click.option("--selection", "selection_path", required=True, type=click.Path())
@click.option("--out", required=True, type=click.Path())
def map_structure(selection_path: str, out: str) -> None:
    """Map statistically supported selection sites onto a LOX structure."""
    _not_implemented()


@main.command()
@click.option("--all-results", "all_results", required=True, type=click.Path())
@click.option("--out", required=True, type=click.Path())
def report(all_results: str, out: str) -> None:
    """Compile all LOXEvoScan outputs into a reproducible final report."""
    _not_implemented()


if __name__ == "__main__":
    main()

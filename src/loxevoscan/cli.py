"""Command-line interface for LOXEvoScan."""

from __future__ import annotations

import json
import logging
import re
from pathlib import Path
from typing import Any, Callable

import click
import pandas as pd
import yaml
from Bio import SeqIO

from . import align as align_module
from . import conservation as conservation_module
from . import fetch as fetch_module
from . import phylogeny as phylogeny_module
from . import report as report_module
from . import selection as selection_module
from . import structure as structure_module

DEFAULT_SPECIES = "Q9TTS3,A0A5F8BQI3,A0A337RZ37,P28300,A0A2Y9PTV6,A0A6P7TGC3"


def _fail(exc: Exception) -> None:
    click.echo(f"ERROR: {exc}", err=True)
    raise click.exceptions.Exit(1)


def _success(command: str) -> None:
    click.secho(f"OK: {command} completed", fg="green")


def _context(ctx: click.Context) -> dict[str, Any]:
    return dict(ctx.ensure_object(dict))


def _config(path: Path) -> dict[str, Any]:
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"Invalid dataset config: {path}")
    return data


def _domains(config: dict[str, Any]) -> dict[str, tuple[int, int]]:
    source = config.get("reference", {}).get(
        "domains", config.get("domain_boundaries", {})
    )
    aliases = {
        "crl": "crl_domain",
        "catalytic": "catalytic_core",
    }
    return {
        aliases.get(name, name): (int(bounds[0]), int(bounds[1]))
        for name, bounds in source.items()
    }


def _species_metadata(config: dict[str, Any]) -> dict[str, dict[str, str]]:
    metadata: dict[str, dict[str, str]] = {}
    species_records = config.get("species", [])
    if species_records:
        for record in species_records:
            metadata[str(record["uniprot_id"])] = {
                "organism": str(record["name"]),
                "category": str(record["category"]),
            }
        return metadata
    for category, organisms in config.get("biomechanical_categories", {}).items():
        for organism in organisms:
            metadata[str(organism)] = {
                "organism": str(organism),
                "category": str(category),
            }
    return metadata


def _write_runtime_config(
    config_path: Path,
    output_dir: Path,
    email: str,
    max_per_species: int,
) -> Path:
    config = _config(config_path)
    config.setdefault("entrez", {})["email"] = email
    config["entrez"]["retmax"] = max_per_species
    config.setdefault("output", {})["sequences_dir"] = str(
        output_dir / "data" / "sequences"
    )
    config["output"]["aligned_dir"] = str(output_dir / "alignment")
    config["output"]["results_dir"] = str(output_dir)
    runtime = output_dir / ".runtime_dataset.yaml"
    runtime.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    return runtime


def _validate_email(_ctx: click.Context, _param: click.Parameter, value: str) -> str:
    if not re.fullmatch(r"[^@\s]+@[^@\s]+\.[^@\s]+", value or ""):
        raise click.BadParameter("must be a valid email address")
    return value


@click.group()
@click.option(
    "--config",
    type=click.Path(path_type=Path, dir_okay=False),
    default=Path("configs/dataset.yaml"),
    show_default=True,
    help="Path to dataset config",
)
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path),
    default=Path("results"),
    show_default=True,
    help="Output directory",
)
@click.option(
    "--log-level",
    type=click.Choice(["DEBUG", "INFO", "WARNING", "ERROR"]),
    default="INFO",
    show_default=True,
)
@click.pass_context
def cli(ctx: click.Context, config: Path, output_dir: Path, log_level: str) -> None:
    """Run the LOXEvoScan comparative molecular evolution pipeline."""

    logging.basicConfig(level=getattr(logging, log_level), format="%(levelname)s: %(message)s")
    output_dir.mkdir(parents=True, exist_ok=True)
    ctx.ensure_object(dict).update(
        config=config,
        output_dir=output_dir,
        log_level=log_level,
    )


@cli.command()
@click.option("--email", required=True, callback=_validate_email, help="NCBI contact email")
@click.option("--max-per-species", type=click.IntRange(1), default=3, show_default=True)
@click.pass_context
def fetch(ctx: click.Context, email: str, max_per_species: int) -> None:
    """Fetch and validate LOX sequences for all configured species."""

    options = _context(ctx)
    try:
        runtime = _write_runtime_config(
            options["config"], options["output_dir"], email, max_per_species
        )
        with click.progressbar(length=1, label="Fetching sequences") as progress:
            fetch_module.fetch_all_species(str(runtime))
            progress.update(1)
        source = options["output_dir"] / "data" / "sequences" / "lox_sequences_annotated.fasta"
        target = options["output_dir"] / "data" / "sequences" / "lox_sequences_raw.fasta"
        if source.exists():
            target.write_bytes(source.read_bytes())
        _success("fetch")
    except Exception as exc:
        _fail(exc)


@cli.command()
@click.option("--input", "input_fasta", type=click.Path(path_type=Path), required=True)
@click.option("--method", type=click.Choice(["mafft", "clustal"]), default="mafft")
@click.option("--max-gap-fraction", type=click.FloatRange(0.0, 1.0), default=0.3)
@click.pass_context
def align(
    ctx: click.Context,
    input_fasta: Path,
    method: str,
    max_gap_fraction: float,
) -> None:
    """Align LOX proteins and filter sequences with excessive gaps."""

    output_dir = _context(ctx)["output_dir"] / "alignment"
    output_dir.mkdir(parents=True, exist_ok=True)
    raw_alignment = output_dir / "lox_aligned_raw.fasta"
    final_alignment = output_dir / "lox_aligned.fasta"
    try:
        if method != "mafft":
            raise ValueError("Clustal is not supported by the installed LOXEvoScan backend")
        align_module.run_mafft(input_fasta, raw_alignment)
        align_module.qc_alignment(raw_alignment, final_alignment, max_gap_fraction)
        _success("align")
    except Exception as exc:
        _fail(exc)


@cli.command()
@click.option("--aligned-fasta", type=click.Path(path_type=Path), required=True)
@click.option("--reference-id", default="P28300", show_default=True)
@click.pass_context
def annotate(ctx: click.Context, aligned_fasta: Path, reference_id: str) -> None:
    """Map reference LOX domain boundaries onto alignment columns."""

    options = _context(ctx)
    output_dir = options["output_dir"] / "annotation"
    output_dir.mkdir(parents=True, exist_ok=True)
    try:
        config = _config(options["config"])
        position_map = align_module.find_reference_position(aligned_fasta, reference_id)
        annotations: dict[str, dict[str, Any]] = {}
        segments_dir = output_dir / "segments"
        for domain, bounds in _domains(config).items():
            start, end = bounds
            segment = segments_dir / f"{domain}.fasta"
            columns = align_module.extract_domain_segment(
                aligned_fasta, domain, start, end, position_map, segment
            )
            annotations[domain] = {
                "reference_start": start,
                "reference_end": end,
                "alignment_start": position_map[start],
                "alignment_end": position_map[end],
                "alignment_columns": columns,
            }
        (output_dir / "domain_annotations.json").write_text(
            json.dumps(annotations, indent=2) + "\n", encoding="utf-8"
        )
        _success("annotate")
    except Exception as exc:
        _fail(exc)


@cli.command()
@click.option("--aligned-fasta", type=click.Path(path_type=Path), required=True)
@click.option("--annotations", type=click.Path(path_type=Path), required=True)
@click.pass_context
def conservation(ctx: click.Context, aligned_fasta: Path, annotations: Path) -> None:
    """Compute entropy profiles and high-load versus low-load delta entropy."""

    options = _context(ctx)
    output_dir = options["output_dir"] / "conservation"
    output_dir.mkdir(parents=True, exist_ok=True)
    try:
        annotations_data = json.loads(annotations.read_text(encoding="utf-8"))
        config = _config(options["config"])
        categories = config["biomechanical_categories"]
        profile_all = conservation_module.compute_conservation_profile(aligned_fasta)
        profile_high = conservation_module.compute_conservation_profile(
            aligned_fasta, categories["high_load"]
        )
        profile_low = conservation_module.compute_conservation_profile(
            aligned_fasta, categories["low_load"]
        )
        delta = conservation_module.compute_delta_entropy(
            profile_all, profile_high, profile_low
        )
        profile_all["domain"] = ""
        for domain, data in annotations_data.items():
            start = int(data["alignment_start"])
            end = int(data["alignment_end"])
            profile_all.loc[profile_all["position"].between(start, end), "domain"] = domain
        profile_all.to_csv(output_dir / "entropy_profiles.csv", index=False)
        delta.to_csv(output_dir / "delta_entropy.csv", index=False)
        _success("conservation")
    except Exception as exc:
        _fail(exc)


@cli.command("build-tree")
@click.option("--aligned-fasta", type=click.Path(path_type=Path), required=True)
@click.option("--bootstrap", type=click.IntRange(1), default=1000, show_default=True)
@click.option("--model", default="TEST", show_default=True)
@click.pass_context
def build_tree(ctx: click.Context, aligned_fasta: Path, bootstrap: int, model: str) -> None:
    """Infer a maximum-likelihood phylogenetic tree with IQ-TREE2."""

    output_dir = _context(ctx)["output_dir"] / "tree"
    output_dir.mkdir(parents=True, exist_ok=True)
    try:
        if model != "TEST":
            raise ValueError("The current phylogeny backend supports model='TEST' only")
        phylogeny_module.run_iqtree(
            aligned_fasta, output_dir / "lox_species", bootstrap=bootstrap, threads=4
        )
        _success("build-tree")
    except Exception as exc:
        _fail(exc)


@cli.command()
@click.option("--codon-fasta", type=click.Path(path_type=Path), required=True)
@click.option("--tree", "tree_file", type=click.Path(path_type=Path), required=True)
@click.option(
    "--analyses",
    default="busted,absrel,fubar,fel",
    show_default=True,
    help="Comma-separated analyses",
)
@click.pass_context
def selection(
    ctx: click.Context,
    codon_fasta: Path,
    tree_file: Path,
    analyses: str,
) -> None:
    """Run selected HyPhy analyses on a codon alignment."""

    options = _context(ctx)
    output_dir = options["output_dir"]
    try:
        config = _config(options["config"])
        domains = _domains(config)
        records = list(SeqIO.parse(str(codon_fasta), "fasta"))
        if not records:
            raise ValueError(f"No codon sequences found in {codon_fasta}")
        length = len(records[0].seq) // 3
        requested = {item.strip().lower() for item in analyses.split(",") if item.strip()}
        unknown = requested - {"busted", "absrel", "fubar", "fel"}
        if unknown:
            raise ValueError(f"Unknown selection analyses: {', '.join(sorted(unknown))}")
        metadata = _species_metadata(config)
        foreground = [
            accession
            for accession, data in metadata.items()
            if data["category"] == "high_load"
        ]
        results: dict[str, Any] = {}
        if "busted" in requested:
            results["busted"] = selection_module.run_busted(
                codon_fasta, tree_file, foreground, output_dir
            )
        if "absrel" in requested:
            results["absrel"] = selection_module.run_absrel(
                codon_fasta, tree_file, output_dir
            )
        if "fubar" in requested:
            results["fubar"] = selection_module.run_fubar(
                codon_fasta,
                tree_file,
                output_dir,
                selection_module._domain_mask(length, domains["propeptide"]),
            )
        if "fel" in requested:
            results["fel"] = selection_module.run_fel(
                codon_fasta,
                tree_file,
                output_dir,
                selection_module._domain_mask(length, domains["crl_domain"]),
            )
        selection_dir = output_dir / "selection"
        selection_dir.mkdir(parents=True, exist_ok=True)
        (selection_dir / "selection_results.json").write_text(
            json.dumps(results, indent=2) + "\n", encoding="utf-8"
        )
        _success("selection")
    except Exception as exc:
        _fail(exc)


def _load_selection_results(path: Path) -> selection_module.SelectionResults:
    data = json.loads(path.read_text(encoding="utf-8"))
    return selection_module.SelectionResults(
        busted=data.get("busted", {}),
        absrel=data.get("absrel", {}),
        fubar=data.get("fubar", {}),
        fel=data.get("fel", {}),
        summary=data.get("summary", {}),
        timestamp=data.get("timestamp", ""),
    )


@cli.command()
@click.option("--delta-entropy", type=click.Path(path_type=Path), required=True)
@click.option("--selection-results", type=click.Path(path_type=Path), required=True)
@click.option("--species", default=DEFAULT_SPECIES, show_default=True)
@click.pass_context
def structure(
    ctx: click.Context,
    delta_entropy: Path,
    selection_results: Path,
    species: str,
) -> None:
    """Download AlphaFold models and map conservation and selection signals."""

    options = _context(ctx)
    output_dir = options["output_dir"] / "structure"
    output_dir.mkdir(parents=True, exist_ok=True)
    try:
        frame = pd.read_csv(delta_entropy)
        values = frame["delta_entropy"].to_numpy(dtype=float)
        identifiers = [item.strip() for item in species.split(",") if item.strip()]
        paths = structure_module.download_alphafold_structures(
            identifiers, output_dir / "alphafold"
        )
        summary = structure_module.generate_structure_report(
            paths,
            values,
            _load_selection_results(selection_results),
            _domains(_config(options["config"])),
            output_dir,
        )
        (output_dir / "structure_summary.json").write_text(
            json.dumps(summary, indent=2) + "\n", encoding="utf-8"
        )
        _success("structure")
    except Exception as exc:
        _fail(exc)


@cli.command()
@click.option("--results-dir", type=click.Path(path_type=Path), required=True)
@click.option("--format", "output_format", type=click.Choice(["pdf", "html", "md"]), default="html")
@click.pass_context
def report(ctx: click.Context, results_dir: Path, output_format: str) -> None:
    """Compile pipeline outputs into a final report."""

    try:
        report_module.generate_final_report(
            results_dir, _context(ctx)["output_dir"], output_format
        )
        _success("report")
    except Exception as exc:
        _fail(exc)


def _invoke_stage(ctx: click.Context, command: click.Command, **kwargs: Any) -> None:
    ctx.invoke(command, **kwargs)


@cli.command("run-all")
@click.option("--email", required=True, callback=_validate_email)
@click.option("--skip-steps", default="", help="Comma-separated pipeline stages")
@click.pass_context
def run_all(ctx: click.Context, email: str, skip_steps: str) -> None:
    """Run or resume the complete LOXEvoScan pipeline."""

    options = _context(ctx)
    output_dir = options["output_dir"]
    state_path = output_dir / ".pipeline_state.json"
    state = {"completed": [], "failed": None}
    if state_path.exists():
        state.update(json.loads(state_path.read_text(encoding="utf-8")))
    skipped = {item.strip() for item in skip_steps.split(",") if item.strip()}
    completed = set(state.get("completed", []))

    protein = output_dir / "data" / "sequences" / "lox_sequences_raw.fasta"
    aligned = output_dir / "alignment" / "lox_aligned.fasta"
    annotations = output_dir / "annotation" / "domain_annotations.json"
    delta = output_dir / "conservation" / "delta_entropy.csv"
    tree = output_dir / "tree" / "lox_species.treefile"
    codon = output_dir / "selection" / "codon_aligned.fasta"
    selection_json = output_dir / "selection" / "selection_results.json"
    stages: list[tuple[str, Callable[[], None]]] = [
        ("fetch", lambda: _invoke_stage(ctx, fetch, email=email, max_per_species=3)),
        (
            "align",
            lambda: _invoke_stage(
                ctx, align, input_fasta=protein, method="mafft", max_gap_fraction=0.3
            ),
        ),
        (
            "annotate",
            lambda: _invoke_stage(
                ctx, annotate, aligned_fasta=aligned, reference_id="P28300"
            ),
        ),
        (
            "conservation",
            lambda: _invoke_stage(
                ctx, conservation, aligned_fasta=aligned, annotations=annotations
            ),
        ),
        (
            "build-tree",
            lambda: _invoke_stage(
                ctx, build_tree, aligned_fasta=aligned, bootstrap=1000, model="TEST"
            ),
        ),
        (
            "selection",
            lambda: _invoke_stage(
                ctx,
                selection,
                codon_fasta=codon,
                tree_file=tree,
                analyses="busted,absrel,fubar,fel",
            ),
        ),
        (
            "structure",
            lambda: _invoke_stage(
                ctx,
                structure,
                delta_entropy=delta,
                selection_results=selection_json,
                species=DEFAULT_SPECIES,
            ),
        ),
        (
            "report",
            lambda: _invoke_stage(
                ctx, report, results_dir=output_dir, output_format="html"
            ),
        ),
    ]

    try:
        for stage, action in stages:
            if stage in skipped:
                click.echo(f"=== Skipping {stage} ===")
                continue
            if stage in completed:
                click.echo(f"=== Resuming: {stage} already completed ===")
                continue
            click.echo(f"=== {stage} ===")
            action()
            completed.add(stage)
            state = {"completed": sorted(completed), "failed": None}
            state_path.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
        _success("run-all")
    except (Exception, SystemExit) as exc:
        state = {"completed": sorted(completed), "failed": stage}
        state_path.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
        if isinstance(exc, click.exceptions.Exit):
            raise
        _fail(exc)


main = cli


if __name__ == "__main__":
    cli()

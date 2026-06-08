# LOXEvoScan Examples

## Quick demo (15-species dataset)

This example runs the complete LOXEvoScan pipeline on a curated 15-species
dataset covering high-, medium-, and low-load biomechanical categories.

### Prerequisites

- Python 3.11+
- MAFFT, IQ-TREE2, and HyPhy installed and available on `PATH`
- `pip install loxevoscan`

### Run

```bash
cd examples/
loxevoscan \
  --config demo_dataset.yaml \
  --output-dir demo_results/ \
  run-all \
  --email your@email.com
```

Expected runtime: approximately 45 minutes, dominated by HyPhy analyses.

Expected output: `demo_results/LOXEvoScan_report.html`

The selection stage requires a codon alignment at
`demo_results/selection/codon_aligned.fasta`. When starting from proteins
alone, prepare matching CDS records before this stage or skip selection with
`--skip-steps selection,structure`.

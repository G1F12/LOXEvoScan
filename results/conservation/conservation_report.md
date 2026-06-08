# LOXEvoScan — Conservation Analysis Report

## Summary Table
| Domain | Mean H (all) | Mean H (high) | Mean H (low) | Mean ΔH | Top variable positions |
|--------|-------------|---------------|--------------|---------|----------------------|
| Signal Peptide | 0.362 | 0.095 | 0.190 | -0.095 | 3, 17, 20, 9, 1 |
| Propeptide | 0.436 | 0.161 | 0.195 | -0.034 | 2, 5, 4, 7, 6 |
| CRL Domain | 0.071 | 0.037 | 0.049 | -0.012 | 63, 49, 80, 3, 5 |
| Catalytic Core | 0.042 | 0.029 | 0.030 | -0.000 | 120, 169, 3, 2, 5 |

## Key Findings

### Expected pattern (negative control validation)
Catalytic core should show lowest entropy across all groups.
CONFIRMED: catalytic_core mean entropy is 0.042; lowest observed domain is Catalytic Core (0.042).

### Propeptide analysis
Mean delta-entropy is -0.034, indicating more conserved in high-load species. Top positions by |delta|: 2, 5, 4, 7, 6.

### CRL domain analysis
Mean delta-entropy is -0.012, indicating more conserved in high-load species. Top positions by |delta|: 63, 49, 80, 3, 5.

## Interpretation
Propeptide shows the strongest mean high-load conservation shift among the target domains. Negative delta-entropy positions identify candidate residues where high-load species are more constrained than low-load species. These patterns support follow-up selection testing focused on propeptide and CRL residues with the largest absolute delta-entropy values.

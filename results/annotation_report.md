# LOXEvoScan Alignment Annotation Report

## Signal Peptide (residues 1-21)
- Sequences: 27
- Alignment columns: 21
- Mean gap fraction: 0.01
- Fully conserved columns: 11

## Propeptide (residues 22-168)
- Sequences: 27
- Alignment columns: 149
- Mean gap fraction: 0.03
- Fully conserved columns: 71

## CRL Domain (residues 169-250)
- Sequences: 27
- Alignment columns: 82
- Mean gap fraction: 0.00
- Fully conserved columns: 74

## Catalytic Core (residues 251-417)
- Sequences: 27
- Alignment columns: 169
- Mean gap fraction: 0.01
- Fully conserved columns: 159

## Domain Extraction Validation
| Domain | Status | Actual reference residues | Expected | Tolerance |
| --- | --- | ---: | ---: | ---: |
| Signal Peptide | PASS | 21 | 21 | ±5 |
| Propeptide | PASS | 147 | 147 | ±15 |
| CRL Domain | PASS | 82 | 82 | ±15 |
| Catalytic Core | PASS | 167 | 167 | ±20 |

## Interpretation
Expected pattern: catalytic_core should show highest conservation
(lowest mean gap fraction, most conserved columns).
If propeptide or CRL show higher conservation than catalytic core,
re-check alignment parameters.

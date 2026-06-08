# Scientific Rationale

## Why LOX?

Lysyl oxidase (LOX) is a copper-dependent extracellular amine oxidase that
initiates covalent crosslinking of collagen and elastin. By oxidizing selected
lysine and hydroxylysine side chains, LOX creates reactive aldehydes that
subsequently form intermolecular crosslinks. This chemistry is central to the
tensile strength, stiffness, and long-term durability of connective tissues.
Tendons, ligaments, vessel walls, skin, and load-bearing fascia therefore
depend on tightly regulated LOX abundance, activation, localization, and
substrate recognition. Vertebrates differ greatly in locomotor regime, body
mass, tendon energy storage, and repetitive strain. Those contrasts provide a
natural comparative experiment for asking whether LOX evolved in association
with chronic biomechanical demand.

LOX is particularly informative because its sequence contains both a strongly
constrained enzymatic core and regulatory regions that can plausibly tolerate
adaptive change. The catalytic domain provides an internal negative control:
residues coordinating copper, lysyl-tyrosylquinone formation, and catalysis
should remain conserved across vertebrates. A load-associated signal confined
to non-catalytic regions is therefore more credible than diffuse acceleration
across the protein.

## Why the propeptide and CRL domain?

LOX is synthesized as a secreted proenzyme. Its N-terminal propeptide controls
processing, trafficking, and latency, and is removed extracellularly by
BMP-1-family proteases near residue 168. Sequence changes around this cleavage
region could alter activation kinetics or tissue-specific availability without
changing catalytic chemistry. The adjacent cysteine-rich scavenger receptor
domain, referred to here as the CRL domain, spans approximately residues
169-250. It contributes to extracellular interactions and is a plausible
determinant of collagen engagement, spatial retention, or substrate
specificity. Together, the propeptide and CRL domain form a mechanistically
coherent target for regulatory and interface evolution.

## Biomechanical load groups

LOXEvoScan groups species by broad, hypothesis-driven loading regimes rather
than by taxonomy. High-load taxa include cursorial or elastic-energy-storage
specialists such as horses, cheetahs, kangaroos, and selected large
quadrupeds. Medium-load taxa represent generalized terrestrial mammals,
including humans, dogs, rats, rabbits, and pigs. Low-load taxa include
lineages whose locomotion reduces sustained tendon loading or differs strongly
from cursorial mechanics, such as bats, sloths, fossorial moles, manatees, and
armadillos. These labels are simplifications, not direct measurements of
tissue stress. Phylogenetic reconstruction and branch-aware tests are
therefore essential to distinguish repeated molecular shifts from shared
ancestry.

## Methods rationale

No single selection test is sufficient. BUSTED asks whether at least one site
on a specified foreground branch set experienced episodic diversifying
selection, providing a gene-wide test of the high-load hypothesis. aBSREL
identifies individual branches with episodic changes and tests whether the
signal is concentrated in particular high-load lineages. FUBAR estimates
persistent site-level selection using a Bayesian framework and has useful
power for recurrent effects across a moderately sized phylogeny. FEL estimates
site-specific nonsynonymous and synonymous rates directly and provides a
complementary likelihood-based analysis, especially for the compact CRL
region. Agreement across branch-level and site-level methods is stronger
evidence than significance from one model alone.

## Outcomes and alternatives

Scenario A is supported when BUSTED detects foreground selection and FUBAR
localizes high-posterior sites near the BMP-1 cleavage boundary. This would
favor adaptive tuning of proenzyme activation. Scenario B is supported when
aBSREL implicates high-load branches and FEL identifies CRL residues,
consistent with differential conservation or adaptation at a
collagen-binding interface. Scenario C is a coherent negative result: absence
of codon-level selection would suggest that biomechanical adaptation occurs
through expression, processing enzymes, tissue architecture, or other
regulatory mechanisms. Mixed outcomes may also reflect imperfect load
classification, limited taxon sampling, alignment uncertainty, or episodic
selection outside the predefined domains.

## Connection to LOXDockAudit

LOXEvoScan and LOXDockAudit address complementary levels of the same
biological narrative. LOXEvoScan identifies evolutionary candidates by asking
where and on which lineages LOX sequence constraints changed. LOXDockAudit can
then evaluate whether those candidate substitutions alter predicted
interactions, docking geometry, or interface plausibility. Conversely,
docking-derived interface residues provide an independent structural prior
for interpreting selection signals. The combined workflow moves from
comparative evidence, through three-dimensional mapping, to mechanistic
hypotheses that can be tested experimentally.

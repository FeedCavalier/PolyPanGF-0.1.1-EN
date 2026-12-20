# Validation

Version 0.1.1 was checked in an independent Python 3.14 environment on Ubuntu.

- All 17 regression tests passed, including portable exports, checksum verification, HTML links, biological identifiers, transactional updates, input validation and species-level occupancy.
- Ruff formatting and undefined-name checks passed.
- The synthetic example completed preparation, identification, orthology, pan-family classification, protein properties, expression, enrichment, TE profiles, plotting and reporting.
- The release wheel was built independently from the source distribution.
- Release text, filenames and nested wheel contents were scanned for machine-specific paths, network addresses and non-English text.

The native external-tool benchmarks documented for version 0.1.0 were not repeated in this packaging update. The bundled example uses imported family assignments and simulated expression and TE data.

Example locations in this distribution are virtual. Runtime checks should be repeated for the external tools selected by each user.

## Biological benchmark protocol for 0.1.2

Use fixed public diploid, tetraploid and octoploid strawberry assemblies with release-matched protein and gene-model annotations. Register accessions, represented chromosome sets and input hashes. Use the same family membership inventory across grouping runs. Run family OrthoFinder and genome-wide pSONIC separately, with the latter using its native whole-proteome inputs and documented relative ploidy.

Choose reference loci with published gene identities or independently reviewed chromosomal correspondence. Record the evidence and expected member relationships before comparing methods. Compare membership by locus pairs across methods, since group IDs are backend-specific. Report reference pairs recovered, false merges, false splits and unassigned loci. When comparing alternate representations of a species, report changes in group occupancy separately from changes in observed copy count. Use `pan.unevaluable` only for explicitly documented assembly or annotation gaps.

The synthetic example and regression tests check software behavior. They do not provide biological accuracy estimates for these native backends.

### 0.1.2 local verification

Windows with Python 3.12 passed 18 regression tests. The synthetic three-dataset
workflow completed from source installation through analysis, plotting and report
generation. Resume, output checksum verification and portable export also passed.
The GitHub Actions workflow defines the Linux and Windows checks for Python 3.9
and 3.12. Those remote jobs run after the changes are pushed.

### 0.1.3 local verification

Windows with Python 3.12 passed 20 regression tests. The synthetic three-ploidy
demo ran through all three post-run commands. A deliberately modified grouping
exercised split and merge detection. Group profiles were checked both with stage
expression and optional anchors, and without expression. PDF, SVG and PNG
exports, resume and output checksum verification were exercised.

### 0.1.4 figure verification

The synthetic demo and supplementary rendering fixtures cover ten standard
plots and three audit figures. The marker and Ka/Ks rendering fixtures exercise
the corresponding file formats with synthetic values. They do not represent
native Ka/Ks estimates or experimental marker measurements.

### 0.1.5 figure verification

The manuscript overview was rendered using the existing strawberry table of
122 orthogroups across 13 species. The real-data group profile used all 23
members of N1.HOG0000060 and 45 unique links from the previously plotted
adjacent-species edge table. These previews are kept outside the software
archive. The local synthetic fixtures exercise the combined atlas, group
comparison and orthogroup profiles with optional data.

### 0.1.6 package verification

On Windows with Python 3.12, 22 regression tests passed. A fresh installation
from the built wheel ran the synthetic example and all three audit commands.
The regenerated HTML report linked the three audit sections and their source
tables. The portable ZIP passed offline verification, and the regression tests
rejected both modified data and members absent from the checksum manifest.

### 0.1.7 report verification

The report layout regression checks that the atlas appears first and that
standalone duplicates are collapsed by default. The reference demo was
regenerated and its relative figure, vector export and source-table links
were checked locally. The resulting project ZIP passed offline verification.

# PolyPanGF

PolyPanGF 1.0 is an English-language toolkit for pan-gene-family analysis across mixed-ploidy genome assemblies. It combines family identification, orthogroup integration, occupancy and copy-number summaries, optional downstream analyses, figures and reports.

The toolkit records species occupancy, dataset copy number, biological ploidy and assembly representation as separate quantities. All paths shown in this documentation are relative examples or virtual placeholders.
<img width="2161" height="2881" alt="download" src="https://github.com/user-attachments/assets/5d93f58b-2912-46b6-810c-619e7038413d" />

## Installation

PolyPanGF requires Python 3.9 or later. Linux is recommended for workflows that call external bioinformatics tools. The bundled import-based workflow also runs on Windows. Install the Python package from the source directory or the supplied wheel.

```bash
python -m pip install .
# Alternatively, install the wheel supplied in dist/
python -m pip install dist/polypangf-1.0-py3-none-any.whl
polypangf --version
```

An optional Conda environment specification includes the Python dependencies and external analysis programs.

```bash
conda env create -f environment.yml
conda activate polypangf-en
python -m pip install .
```

The pSONIC Python script is installed separately from its official repository. Its Python interpreter must provide igraph. Third-party programs retain their original licenses.

## Quick start

```bash
polypangf init demo
polypangf validate -c demo/config.json
polypangf doctor -c demo/config.json
polypangf run -c demo/config.json
polypangf run -c demo/config.json --resume
polypangf status -c demo/config.json --verify
polypangf export -c demo/config.json -o demo_results.zip
polypangf verify-export demo_results.zip
```

The generated example uses explicitly synthetic data. It exercises the Python workflow without requiring HMMER or orthology programs. Real biological analyses use user-supplied proteomes, annotations and analysis inputs.

## Commands

| Command | Function |
|---|---|
| `init` | Generate a runnable synthetic project |
| `validate` | Check configuration, manifest, FASTA and GFF3 inputs |
| `doctor` | Inspect dependencies required by the selected modules |
| `prepare` | Standardize IDs, map protein models and validate CDS translations |
| `identify` | Search HMM profiles or import candidates and select supported isoforms |
| `synteny` | Prepare whole-proteome OrthoFinder and MCScanX inputs for pSONIC |
| `orthology` | Import groups, run family OrthoFinder or invoke official pSONIC |
| `pan` | Calculate occupancy classes, presence matrices, copy counts and accumulation |
| `properties` | Calculate protein length, molecular weight, theoretical pI and GRAVY |
| `tree` | Run MAFFT and FastTree |
| `motifs` | Discover MEME motifs and scan all candidates with FIMO |
| `expression` | Summarize stage expression, Tau and within-group correlations |
| `enrichment` | Test GO, KEGG or custom annotation enrichment |
| `te` | Calculate oriented TE coverage and length-matched background profiles |
| `kaks` | Run MAFFT, PAL2NAL and PAML YN00 on eligible pairs |
| `duplication` | Import standardized duplication-type assignments |
| `markers` | Match processed single-nucleus or spatial marker records |
| `plot` | Export PDF, SVG and 300 dpi PNG figures |
| `report` | Generate an HTML report and Markdown summary |
| `run` | Execute the configured workflow |
| `status` | Inspect completed stages and failed work directories |
| `export` | Create a path-sanitized result ZIP with checksums |
| `verify-export` | Verify the contents and checksums of an exported ZIP offline |

Use `polypangf COMMAND --help` for command-specific options. Analysis commands accept the following common arguments.

| Option | Meaning |
|---|---|
| `-c`, `--config` | JSON or YAML configuration |
| `-o`, `--output` | Override the result directory |
| `-t`, `--threads` | External-program thread allocation |
| `--seed` | Random seed |
| `--resume` | Reuse outputs after input, code and output hash verification |
| `--force` | Recompute target stages and prerequisites |
| `--dry-run` | Print the execution plan without creating analysis output |
| `-v`, `--verbose` | Enable debug logging |
| `-q`, `--quiet` | Show errors and the final JSON result |

`run --stages identify,pan` selects target stages and resolves their prerequisites. `validate --quick` skips complete sequence parsing. `status --verify` checks output hashes. A single dataset supports independent identification and protein-property analyses. Pan-family comparisons require at least two independent occupancy units.

## Dataset manifest

The manifest is a tab-separated table. File paths are interpreted relative to the manifest. Required columns follow.

| Column | Meaning |
|---|---|
| `dataset` | Unique assembly or material code, starting with a letter |
| `species` | Species identifier shared by assemblies of the same species |
| `ploidy` | Biological ploidy, such as 2, 4 or 8 |
| `represented_sets` | Basic chromosome sets or phased complements represented by the input |
| `proteins` | Protein FASTA, optionally gzip-compressed |

Optional columns are `gff`, `cds`, `model_map`, `role` and `relative_ploidy`. Dataset names support letters, digits, underscores and hyphens. `role` accepts `analysis` or `outgroup`. Outgroups contribute to orthology inference. Occupancy summaries use analysis datasets.

Automatic pSONIC preparation requires an explicit positive `relative_ploidy` for every dataset. These values describe relative copy expectations for the compared lineages.

`model_map` requires `protein_id` and `gene_id`. Optional columns are `transcript_id`, `cds_id` and `unit_type`. Use a unique protein identifier with `unit_type=protein` for an unmapped model. The toolkit flags protein-based units as `protein_id_assumption`. Namespaces separate identical original IDs from different datasets.

GFF3 coordinates are 1-based and closed. TE coordinates are 0-based and half-open. CDS sequences enter Ka/Ks analysis after successful frame and translation checks. Conflicting coordinates, duplicate FASTA IDs and shared placeholder locus IDs produce explicit errors.

The default invalid-protein policy is `error`. Set `preparation.invalid_protein` to `mask` to replace invalid residues with X, or to `skip` to exclude affected models. Actions are recorded in `prepare/sequence_audit.tsv`.

## Family configuration

```yaml
schema_version: 1
family: ExampleFamily
manifest: datasets.tsv
output: results
threads: 8
seed: 42
identification:
  profiles:
    - label: family_domain
      path: profiles/family_domain.hmm
      primary: true
    - label: accessory_domain
      path: profiles/accessory_domain.hmm
      primary: false
  domain_evalue: 1.0e-5
  min_domain_coverage: 0.0
  architecture_rules:
    - label: combined_architecture
      requires: [family_domain, accessory_domain]
    - label: family_domain_only
      requires: [family_domain]
orthology:
  backend: orthofinder
pan:
  unit: species
  softcore_fraction: 0.9
```

Profile files are supplied by the user. Architecture rules are evaluated in order. Detailed subfamily assignments can use specialized classifiers or curated references. Existing candidates can be supplied through `identification.candidates`, using columns `dataset`, `protein_id` and optional `architecture`.

## Orthology backends

### Imported groups

```yaml
orthology:
  backend: import
  groups: groups.tsv
```

The input accepts a long table with `group,dataset,gene_id` or an OrthoFinder-style wide table. Unknown members produce errors by default. Set `allow_nonfamily: true` when extracting a target family from whole-genome groups. Dataset columns must match declared datasets. Repeated or multiply assigned candidates produce errors. Unassigned candidates are reported separately.

### Family OrthoFinder

```yaml
orthology:
  backend: orthofinder
  search: diamond
```

This backend runs OrthoFinder on the identified family candidates and records the family-level inference scope.

### Native pSONIC

```yaml
orthology:
  backend: psonic
  script: /path/to/software/pSONIC.py
  python: /path/to/environment/bin/python
```

Automatic preparation runs whole-proteome OrthoFinder and MCScanX. Every representative must have usable coordinates. Family-supported representatives are selected for target-family loci, and the longest proteins represent other declared loci.

Precomputed whole-genome inputs can be supplied explicitly.

```yaml
orthology:
  backend: psonic
  script: /path/to/software/pSONIC.py
  prefix: /path/to/genome_inputs/project
  groups: /path/to/genome_inputs/Orthogroups.tsv
  sequence_ids: /path/to/genome_inputs/SequenceIDs.txt
  species_ids: /path/to/genome_inputs/SpeciesIDs.txt
  ploidy: /path/to/genome_inputs/relative_ploidy.tsv
```

The prefix identifies `.gff`, `.tandem` and `.collinearity` files with OrthoFinder-compatible gene codes. The relative-ploidy file contains one tab-separated line in OrthoFinder species-column order. The adapter restores column names to the official headerless output before extracting family members.

For MCScanX distributions that omit tandem-edge output, the adapter derives edges between adjacent genes supported by BLAST E-values no greater than 1e-5. The source is recorded in `tandem_source`. Precomputed input mode accepts externally prepared tandem edges.

## Occupancy and copy-number interpretation

`pan.unit` accepts `species` or `dataset`. Multiple assemblies of one species contribute one species-presence vote. Dataset copy counts are retained separately.

- Core groups occur in every occupancy unit.
- Specific groups occur in one unit.
- Softcore groups meet the configured occupancy threshold among the remaining groups.
- Shell groups contain the remaining multi-unit groups.

Unassigned candidates form a separate category. `copies_per_represented_set` divides observed copies by declared represented sets. It is a descriptive quantity whose interpretation depends on assembly and annotation completeness. Optionally provide a tab-separated file via `pan.unevaluable` with columns `group` and `dataset`. List group–dataset pairs whose absence cannot be assessed because of assembly or annotation limitations. A detected locus overrides missing evidence from another assembly of the same species. A species without a detection is unevaluable if any declared assembly of that species is unevaluable. Empty matrix cells indicate unevaluable observations, while zero indicates a group was not detected. Occupancy classes use the evaluable denominator and require at least two evaluable units. Accumulation curves use only groups with complete unit coverage information.

## Optional analyses

```yaml
tree: {}
motifs:
  number: 10
  min_width: 6
  max_width: 50
  pvalue: 0.0001
expression:
  dataset: OCT
  matrix: expression.tsv
  samples: samples.tsv
  permutations: 19999
  min_max_expression: 1
enrichment:
  dataset: DIP
  database: GO
  term2gene: genome_GO.tsv
  min_term_size: 2
  fdr: 0.05
te:
  intervals: TE_intervals.tsv
  chrom_sizes: chromosome_sizes.tsv
  flank: 2000
  bins_per_region: 30
kaks:
  anchor: DIP
  min_codons: 50
  min_coverage: 0.7
  min_ks: 0.01
  max_ks: 2
  max_omega: 99
  timeout: 300
duplication:
  table: duplication_types.tsv
  source_method: DupGen_finder
markers:
  table: marker_records.tsv
  fdr: 0.05
```

### Expression

The matrix contains `gene_id` and numeric sample columns. Sample metadata contains `sample,stage`. Stages follow their first appearance in metadata, and replicate values are averaged per stage. Missing genes are recorded explicitly. Values must be finite and nonnegative.

Tau describes stage specificity. Within-group correlations use log(1+value) trajectories and equal weighting across evaluable multicopy groups. The one-sided permutation test fixes group sizes and uses a plus-one correction. Set `expression.permutation_strata: architecture` to shuffle only among loci with the same candidate architecture, preserving the architecture composition within each group. The default `none` preserves unstratified behavior.

### Enrichment

Annotations contain `gene_id,term` and optional `description`. Annotated genes define the default background. An optional `background` table can specify gene IDs, and `valid_terms` can restrict terms to a species-appropriate catalog.

Whole-family tests and pooled coverage-class tests are adjusted separately. Each scope includes tested terms with zero foreground hits. Categories require annotated members, and Unassigned is evaluated separately. GO and KEGG can be run with separate configurations and result directories.

### TE environment

TE intervals contain `dataset,chrom,start,end`. Supply intervals already classified as TEs. Intersecting intervals are merged before coverage calculation. Background genes are selected from the same chromosome by nearest length, with anchor relationships retained when a background gene is reused.

`chrom_sizes` contains `dataset,chrom,length` and supports chromosome-boundary clipping. Missing TE chromosome records produce unavailable profiles. Without chromosome lengths, negative upstream coordinates are clipped to zero and terminal regions follow supplied coordinates.

### Ka/Ks and duplication

Ka/Ks analysis uses dataset pairs with one member each in the current group. Optional `anchor` restricts comparisons. Pair estimates, excluded comparisons and group medians are exported separately.

Duplication tables contain `dataset,gene_id,duplication_class`. Supported types are `wgd_segmental,tandem,proximal,transposed,dispersed,unsupported`. Missing assignments are labeled `not_evaluated`. This module imports results produced by tools such as DupGen_finder.

### Marker tables

Marker tables contain `dataset,gene_id,assay,stage,cluster,padj`. Matched records, significant membership breadth and unmatched records are exported separately. Full cell or spatial count-matrix clustering is performed using the corresponding specialist workflows.

## English runtime and portable exports

The CLI and external-program wrapper use `LANG=C.UTF-8`, `LC_ALL=C.UTF-8` and `LANGUAGE=en`. Input identifiers support UTF-8. English documentation, examples and release metadata use portable names and virtual example paths.

Each local stage records the execution-time configuration, Python version, external executable hashes and detectable version banners, elapsed time and provenance. A project lock prevents concurrent writes. Transactional stage publication retains the previous complete result when recomputation fails.

`export` replaces recorded machine paths and host identifiers with virtual example values in shared text artifacts. Relative HTML links are retained. Stage manifests describe execution-time hashes, while `EXPORT_SHA256SUMS.txt` verifies redistributed bytes. Use the local project directory for resumed analysis and the exported archive for review or sharing.

## Validation and development

```bash
python -m pip install -e .
python -m unittest discover -s tests -v
```

See `VALIDATION.md` for the release validation scope and `PRIVACY.md` for distribution checks. Functional regression checks and method-performance benchmarks are recorded as separate activities. PolyPanGF is available under the MIT License. Third-party software and data retain their source licenses.

## Method references

- pSONIC, DOI 10.1093/g3journal/jkab170. https://github.com/conJUSTover/pSONIC
- OrthoFinder, DOI 10.1186/s13059-019-1832-y. https://github.com/OrthoFinder/OrthoFinder
- MCScanX, DOI 10.1093/nar/gkr1293.
- HMMER, DOI 10.1371/journal.pcbi.1002195.
- MAFFT, DOI 10.1093/molbev/mst010.
- FastTree, DOI 10.1371/journal.pone.0009490.
- PAL2NAL, DOI 10.1093/nar/gkl315.
- YN00, DOI 10.1093/oxfordjournals.molbev.a026236.

## Post-run audits and group figures

Run these commands against an existing project with completed pan-family results.

```bash
polypangf stability -c demo/config.json
polypangf compare-groups -c demo/config.json --alternate alternate_groups.tsv
polypangf group-profile -c demo/config.json --group DEMO_CORE
polypangf group-profile -c demo/config.json --gene a1 --dataset DIP --force
```

- **Stability** reports the lowest and highest possible occupancy in the full panel and the resulting range of classes when unevaluable units are resolved. It also reports changes after omitting each unit when at least three units are available. With species occupancy, it substitutes each available assembly in turn for the pooled evidence from the same species. Membership is held fixed in each scenario. These results describe sensitivity of coverage classification.
- **Comparison** accepts a long TSV with `group,dataset,gene_id` or an OrthoFinder-style wide table on the same family inventory. Pre-filter whole-genome tables to the analysis panel and target family. Group names can differ between files. Output includes locus assignments, overlap sizes, group splits and merges, and counts of pairs placed together. A split or merge is relative to the designated baseline.
- **Group profiles** export PDF, SVG and 300 dpi PNG with dataset-level copy counts and member coordinates. If the project has matching stage expression, the profile adds an aligned heatmap of log2-transformed stage means. Pale gray in the heatmap means expression is unavailable. Supply `--anchors anchors.tsv` to annotate direct same-group links using a deduplicated set of `uid_a,uid_b` pairs. Coordinates refer to each member's named chromosome. Each panel ships with its source table. Figures use dataset IDs so they remain readable with multiple assemblies per species.

Each audit writes to its own directory in the project results. Use `--resume` to reuse matching results or update them when inputs change. Use `--force` to regenerate a figure for a new query.

## Figure design

The figure suite uses a shared palette for occupancy classes and a gray-violet
fill for unavailable observations. Protein properties and sensitivity use
boxes with half-density overlays. Group-median Ka/Ks uses a mirrored density
around the box. Densities are drawn when there are at least five values
and at least three distinct observations. Boxes show quartiles and the median.
Whiskers use 1.5 times the interquartile range, and squares mark outliers.
Density widths are normalized within each class. Accumulation uses filled
steps to represent an exact expectation at each integer subset size.
TE panels show mean bin-level coverage and the family-minus-background
difference. Enrichment separates the foreground fraction and overlap count from
adjusted significance. Group profiles show actual coordinate intervals and
preserve the order of member rows across position and expression panels.
Axes adapt chromosome coordinates to bp, kb or Mb.

The density and matrix implementations adapt design patterns from the official
[Matplotlib violin plot gallery](https://matplotlib.org/stable/gallery/statistics/violinplot.html)
and [annotated heatmap gallery](https://matplotlib.org/stable/gallery/images_contours_and_fields/image_annotated_heatmap.html).
Plots export to vector PDF and SVG plus 300 dpi PNG. Very large heatmap layers
are rasterized independently, keeping labels and legends editable in vector exports.

### Manuscript overview and orthogroup evidence figures

The primary `pan_family_atlas` joins expected sampling accumulation, coverage
class counts, occupancy and representation-adjusted copy number. Both matrices
share their orthogroup order. The annotation strip maps group categories to the
matrix columns, and the marginal bars show the number of detected groups per
occupancy unit. The orthogroup figure aligns its genomic positions with a
symmetric matrix of supplied direct anchors and the stage-expression matrix
when available. Uncolored off-diagonal cells indicate a pair without a record
in the supplied anchor table. Group comparisons also provide a shared-membership
matrix for up to 12 of the largest overlapping groups on each side. The TSV
outputs retain the complete comparison.

Figure design references include the paper's
[ComplexHeatmap code](https://github.com/jokergoo/ComplexHeatmap_v2_paper_code)
for aligned genomic matrices and annotations, the
[PGFAT study](https://doi.org/10.1016/j.indcrop.2026.123397)
for the pan-family overview, and
[GENESPACE](https://doi.org/10.7554/eLife.78526)
for the joint presentation of genomic position and homology evidence.

## Review and share a completed project

Open `results/report/report.html` in a browser to review the analysis and its
figures. To include audit figures, first run the post-run audit commands and then
refresh the report with `polypangf report -c demo/config.json --resume`. An
included audit links its vector PDF and source table. The report flags audits
whose inputs changed or whose listed files failed verification.

Run `polypangf status -c demo/config.json --verify` to verify outputs in the
working project. After exporting, run `polypangf verify-export demo_results.zip`
on the sender or recipient computer. This checks that the archive contains
exactly the files listed in its checksum manifest and that their bytes match.
The recipient needs the ZIP file only. The checksum validates integrity against
the enclosed manifest.

The HTML report opens with the combined atlas. Its component panels and raw
run summaries are in collapsed sections. Individual plot files remain
available for reuse. Main figures link to their vector exports.

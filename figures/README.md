# Figures and supporting data for the paper

These figures and small data tables summarize the organisms detected with
siphonophores and the relationships and distributions of their bacteria.
The [paper-to-analysis index](../README.md#finding-analyses-from-the-paper)
connects them to the Results sections. Figure numbers below refer to the current
manuscript and S1 Appendix. Supplementary figures use letters A–H; tables use A–C.

The [sample metadata guide](../docs/sample_metadata.md) defines museum, BioSample,
collecting-event, tissue-sample, and analysis identifiers. It also links the
remaining metadata gaps and describes how to update this table independently
of sequence analyses.

The [host-depletion mapping table](host_depletion/mapping_stats.md)
([TSV](host_depletion/mapping_stats.tsv)) gives input reads, percent removed,
and retained reads for each reference-bearing sample. See the
[reporting workflow](../docs/host_depletion_report.md) to rebuild it from the
existing mapping summaries.

Figure 1 is an explanatory methods drawing maintained with the manuscript.
The retained `overview/study_overview.pdf` concept sketch has photo placeholders
and is not that manuscript figure.
It is separate from the generated [Snakemake rule graphs](../docs/workflow/README.md#read-the-graphs),
which describe computational dependencies. The manuscript builds from selected
copies of figures and tables; it does not read files from this repository at
compilation time.

## Selected figures and source tables

| Paper figure | Figure file | Supporting data |
| --- | --- | --- |
| Figure 2: bacteria across hosts | [Microbial distributions](overview/microbial_host_distribution.pdf) | [Host counts and denominators](overview/microbial_host_distribution.tsv), [genome assignments](overview/microbial_display_assignments.tsv) |
| Figure 3: bacterial relationships | [Metamycoplasmataceae tree](mycoplasmatales/phylogeny_focus.pdf) | [Tree data and labels](mycoplasmatales/source_phylogeny_focus.tsv) |
| Figure 4: eukaryotic associates | [Eukaryote evidence](overview/eukaryote_evidence.pdf) | [Displayed evidence](overview/eukaryote_display.tsv), [full evidence table](cohort/eukaryote_evidence.tsv) |
| Fig A in S1 Appendix: host sampling | [Samples by host](cohort/sampling.pdf) | [Sampling counts](cohort/host_sampling.tsv), [sample metadata](cohort/sample_metadata.tsv) |
| Fig B in S1 Appendix: collection depth | [Depth and host context](collection_context/depth_host_overview.pdf) | [Specimen records](collection_context/library_context.tsv), [depth summaries](collection_context/depth_summary.tsv) |
| Fig C in S1 Appendix: occurrence of the DT-68 bacterial lineage | [Nanomia and Resomia comparison](collection_context/dt68_depth_context.pdf) | [Specimen records](collection_context/dt68_specimens.tsv), [depth summaries](collection_context/dt68_depth_summary.tsv) |
| Fig D in S1 Appendix: tissue and region | [Tissue and regional context](collection_context/tissue_context.pdf) | [Tissue counts](collection_context/tissue_summary.tsv), [regional counts](collection_context/tissue_region_incidence.tsv) |
| Fig E in S1 Appendix: recurrent mycoplasmas | [Mycoplasmatales incidence](cohort/mycoplasmatales_incidence.pdf) | [Positive and total specimens](cohort/mycoplasmatales_incidence.tsv) |
| Fig F in S1 Appendix: matched host and region comparisons | [Targeted bacterial incidence](coauthor_metadata/targeted_incidence.pdf) | [Incidence counts](coauthor_metadata/targeted_incidence.tsv), [community tests](coauthor_metadata/community_tests.tsv), [tested specimens](coauthor_metadata/community_membership.tsv) |
| Fig G in S1 Appendix: depth and associate detections | [Depth patterns](coauthor_metadata/depth_patterns.pdf) | [Specimen context](coauthor_metadata/specimen_context.tsv), [depth summaries](coauthor_metadata/depth_incidence.tsv), [depth design](coauthor_metadata/host_depth_design.tsv) |
| Fig H in S1 Appendix: human and laboratory-associated sequences | [Human/C. acnes distributions](contamination/human_cutibacterium.pdf) | [Excluded libraries](../config/excluded_libraries.tsv), [contaminant taxa](../config/contaminant_taxa.tsv), [human-read screen](human_screen/sample_summary.tsv) |

PDFs are vector figures; PNG files alongside them are previews. The
[cohort tables](cohort/) retain the 213 screened libraries and flag excluded
libraries and contaminant detections. Biological figures use the 209
retained specimens and omit contaminant taxa; sampling and contamination
figures show the original screened cohort. The microbial-distribution cells count each specimen once
per displayed group. The eukaryote figure shows only specimens with accepted detections;
its broad taxonomic groups are not comparable measures of species richness.
[Collection-context methods](../docs/collection_context_analysis.md) explain the
recorded versus assigned depths and the overlap of host, tissue and geography.

Table 1 uses the [domain summary](overview/domain_summary.tsv).
The supplementary tables summarize detection-threshold sensitivity
(Table A in S1 Appendix), inventory the accompanying data (Table B) and
report bacterial profiles for individual *Physalia* specimens (Table C).
See the
[statistical methods](../docs/workflow/phase6_analysis/README.md) for sensitivity
outputs and the [trematode comparison](../docs/waki_sequence_comparison.md) for
additional marker evidence.
The [supporting-data export](../tables/README.md) includes the complete selected
genome-quality, phylogenetic, statistical and trematode-comparison files.

### Bacterial detections at three breadth thresholds

The [threshold table](cohort/bacterial_thresholds.tsv) contains one row per
library and genome detected at any of the three breadth thresholds in
Table A. It excludes decoy genomes and retains flags for contaminants and
excluded libraries. Select `biological_include=true` for the biological
comparisons, then count rows graded `validated` or `high_confidence` in
the relevant column.

| Genome breadth | Grade column | Detections |
| --- | --- | ---: |
| 5% | `grade_at_5pct` | 750 |
| 10% (primary) | `grade` | 507 |
| 20% | `grade_at_20pct` | 342 |

The [primary detection table](cohort/bacterial_detections.tsv) covers
only pairs passing the 10% rule. The [export script](../scripts/export_bacterial_thresholds.py)
uses the original grades in the [reporting directory](../config/reporting_sources.json)
and verifies their [checksum](cohort/source_checksums.tsv). Run
`python3 scripts/export_bacterial_thresholds.py` from the repository root
if the original `grades/bacterial_grades.tsv` is available under that
directory. A public clone already contains the exported table.

### Detritus-associated bacteria in *Nanomia*

The [genome matches](cohort/nanomia_detritus.tsv) and
[specimen summary](cohort/nanomia_summary.json) cover the same three
groups examined in *Physalia*. The [summary script](../scripts/summarize_nanomia.py)
uses the primary detections, [host metadata](cohort/sample_metadata.tsv)
and [list of genera](../config/physalia_detritus.json). Each specimen counts
once per group even when reads match several reference genomes.
The specimens were flash-frozen while alive. These detections alone cannot
distinguish associations during life from bacteria on particles collected
with the specimens.

To regenerate the *Nanomia* files and check both exports against the
reported results, run the following from the root of a public clone with
Python 3.10 or later. Only the standard library is needed.

```bash
python3 scripts/summarize_nanomia.py
python3 tests/test_bacterial_exports.py
```

### Detritus-associated bacteria in *Physalia*

The [specimen profiles](physalia_detritus/specimen_profiles.tsv) give the
fractions assigned to *Pseudoalteromonas*, *Alteromonas* and *Vibrio*.
[Community tests](physalia_detritus/community_tests.tsv) compare host and
regional differences before and after excluding detections of these groups.
The [analysis plan](../docs/physalia_detritus_review_plan.md) explains why
these fractions cannot establish when the bacteria grew.

To regenerate Table C and the manuscript values from the published tables,
run `python3 scripts/export_physalia_detritus.py` from the repository root.
The [full analysis](physalia_detritus/README.md) also needs the original
[classifier reports](../docs/workflow/screens/README.md), their provenance
and the [bacterial grades](../docs/workflow/phase6_analysis/README.md)
under `data/results/`. These intermediate files are outside Git.
Use the [statistics environment](../envs/stats.yaml) and set `rscript`
in the [configuration](../config/physalia_detritus.json) to the local
Rscript executable. The workflow invokes the export automatically.

The [run record](physalia_detritus/provenance.json) identifies the base
revision and the exact scripts by checksum. Before publication we verified
the input and output checksums, matched both baseline community tests to
the [original tests](coauthor_metadata/community_tests.tsv) and confirmed
that the manuscript copies matched the exported files.

### Other specimen comparisons

The [metadata comparison bundle](coauthor_metadata/) also contains tissue
incidence, current host-depletion summaries and the historical fixed-catalog
read-handling comparison. [Methods and interpretation](../docs/coauthor_metadata_analysis.md)
describe which host and regional contrasts can be tested and where tissue and
depth remain confounded with sampling.

The [human-screen bundle](human_screen/) contains per-library prefix counts,
simulated controls and representative-sequence comparisons against broader
references. The [human/C. acnes bundle](human_cutibacterium/) gives the descriptive
specimen join. The [contamination distributions](contamination/) show the
criteria used to exclude four libraries; all downstream biological summaries
set aside the taxa in the [contaminant list](../config/contaminant_taxa.tsv).
The retained bundles include generated manuscript values and provenance; the
[human-read guide](../docs/human_read_screen.md) explains the selected-prefix
denominators and identification limits.

## Rebuild figures from accepted results

Use [current cohort and downstream reporting](../docs/expanded_reporting.md)
for the selected inputs and complete reporting sequence. The
[reviewed reporting workflow](../docs/viral_reporting_review.md) rebuilds cohort,
collection-context and overview figures from completed evidence, while the
[metadata workflow](../docs/coauthor_metadata_analysis.md) produces the matched
host/region and depth panels. The retained bacterial tree
has its own [figure guide](mycoplasmatales/README.md).
These reporting stages require completed upstream results. They do not run
sequence assembly or read mapping.

The figure producers are:

- [build_cohort.py](build_cohort.py): sample metadata, sampling, detections and
  Mycoplasmatales incidence. Publication host names are applied to the frozen
  analysis metadata while the original study names are retained.
- [plot_mycoplasmatales_figures.py](../workflow/scripts/plot_mycoplasmatales_figures.py):
  the focused bacterial tree.
- [analyze_collection_context.py](../scripts/analyze_collection_context.py) and
  [plot_collection_context.py](plot_collection_context.py): depth, tissue and
  regional summaries and figures.
- [Metadata workflow](../workflow/coauthor_metadata.smk): Figs F–G in S1 Appendix,
  matched community comparisons and host-reference summaries, using completed
  evidence tables as described in the [metadata guide](../docs/coauthor_metadata_analysis.md).

The small human-screen and C. acnes reports have separate bounded workflows;
their [workflow index](../docs/workflow/README.md) links the methods and entry points.

### Biological overview figures

Figures 2 and 4 are generated by
[plot_associate_overview.py](plot_associate_overview.py), connected through
`expanded_overview` in the expanded reporting workflow. The script can also be
run separately from completed tables. First generate the cohort and collection-context tables with the
reviewed reporting workflow above. Then, from the analysis repository root, use the
Yale plotting environment through SLURM. The
[reporting guide](../docs/expanded_reporting.md) gives the workflow launcher
and the `expanded_overview` target. Use the `ycga` partition and GPFS for
job I/O.

This reads the accepted sample metadata, bacterial, viral and eukaryote detections,
and host summaries. It writes figures and source tables under `figures/overview/`.
The recorded plotting environment uses Python 3.11.4, Matplotlib 3.7.1 and NumPy
1.24.2; manifests record the runtime used for each export. Large sequence inputs
are not needed for these plots, but the accepted upstream tables are required.
There is no separate dry-run mode for this plotting script.

## Source identity and checks

[Cohort checksums](cohort/source_checksums.tsv), the
[tree manifest](mycoplasmatales/manifest.json),
[collection-table provenance](collection_context/provenance.json),
[collection-plot manifest](collection_context/plot_manifest.json), and
[overview manifest](overview/manifest.json) identify the inputs, producing code
and outputs. The metadata and human-related bundles have their own provenance:
[metadata comparisons](coauthor_metadata/provenance.json),
[human screen](human_screen/provenance.json),
[human/C. acnes comparison](human_cutibacterium/provenance.json).
The [supporting-data provenance](../tables/provenance.json) identifies the
original analysis paths and checksums for the additional tables and selected
marker sequences.

The repository's [graph-freshness CI workflow](../.github/workflows/rulegraphs.yml)
checks the generated workflow graphs in its configured data-access environment.
[Graph regeneration and checks](../docs/workflow/README.md#regenerate-and-check-the-graphs)
use the same generator locally. These checks concern dependency diagrams;
figure and scientific-result validation are recorded in the producer manifests.

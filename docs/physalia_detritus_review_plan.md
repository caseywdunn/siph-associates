# Physalia detritus-associated bacterial profiles: reviewer-requested check

Decision recorded 2026-12-15 before calculating the new summaries.

The authors report that many specimens were collected alive as they washed
ashore and others were already stranded. Individual condition and preservation
intervals are too incomplete for a defensible live/stranded comparison. Do not
infer those labels from locality or from bacterial composition.

Use the existing pre-host-depletion Kraken2/Bracken reports for all 151 retained
Physalia libraries. Prespecify Pseudoalteromonas, Alteromonas and Vibrio from
Tinta et al. 2020 (doi:10.3389/fmicb.2020.590995), already discussed in the paper.
These are jellyfish-detritus users, also found with living jellyfish, not
validated post-mortem indicators or an exhaustive decomposition community.

For each specimen, derive bacterial ancestry from the Kraken report tree;
calculate the combined Bracken estimated fragments for these three genera as a
fraction of all bacterial genus estimates. Keep non-bacterial assignments out
of this denominator. Report a descriptive majority threshold >50%. Also report
Kraken genus-clade fragments divided by all Bacteria-clade fragments, preserving
bacterial assignments above genus level; agreement is an algorithmic check, not
an independent biological validation. Include total screened fragments and
bacterial assignment fraction. Use raw profiles with no post hoc taxon removal;
these are classifier estimates, not the validated genome detection catalog,
and cannot estimate viability, absolute bacterial load, or timing of growth.

Summarize all host/region groups and the existing tentacle-only contrasts:
P. utriculus across Pacific regions, and Physalia species within SW Pacific.
Use the original single-flowcell eligibility for comparison with formal tests.
A bounded sensitivity omits the three genera from validated genome-target
presence profiles and repeats the two estimable primary contrasts with the
same input-pair/flowcell adjustment, 9999 permutations and seed. Reconstruct
and verify the current baseline first. Preserve original outputs. Report loss
of estimability or sample exclusions explicitly. This evaluates dependence on
these detected groups; it does not remove or measure preservation confounding.

Record input hashes, database identity and source provenance, scripts, settings,
per-sample tables and checks. Stage reviewed results for manuscript use. Do not
rerun sequence processing or invent missing specimen conditions.

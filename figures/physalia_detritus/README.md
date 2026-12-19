# Reviewer-requested Physalia detritus check

Run from the analysis repository root:

```
python3 scripts/run_physalia_detritus_review.py
python3 scripts/export_physalia_detritus.py
python3 tests/test_physalia_detritus.py
```

`specimen_profiles.tsv` covers all 151 retained Physalia libraries; no new
specimen exclusions. `group_summary.tsv` includes the tentacle-only comparison
sets and their single-flowcell subsets. `community_tests.tsv` reconstructs the
current primary analyses and then removes validated targets assigned to the
three prespecified genera. Sample membership is unchanged in both tests.

The candidates collectively exceed 50% of bacterial genus estimates in one
specimen, YPM-IZ-110972 (P. physalis, NE Atlantic): 53.12% by Bracken and
52.07% by Kraken. The median across specimens is 2.06% (range 0.69–53.12%).
No specimen in either restricted host/region comparison exceeds 50%.
After candidate removal, the SW Pacific host contrast remains significant
(n=30, R²=13.05%, P=0.0002, BH q=0.0004); the P. utriculus regional contrast
remains nonsignificant (n=31, R²=6.16%, P=0.3316, q=0.3316).

These are **not decomposition classifications**. The candidates can occur on
living jellyfish, omit other detritus users, and the classifiers miss organisms
absent from their database. Relative estimates include possible background or
misclassified reads and cannot measure biomass, viability or timing of growth.
In particular, the standard reference database does not represent the focal
novel Metamycoplasmataceae adequately. The omission test uses independently
validated genome targets, but it cannot remove preservation confounding or
prove that host identity causes the remaining differences.

The original three strong Vibrionales libraries were already absent before
this study's cohort was defined. Results apply to this prefiltered cohort.
See `docs/physalia_detritus_review_plan.md`, `profile_provenance.json` and
`provenance.json` for the decision, exact inputs and execution checks.

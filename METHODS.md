# CX3CR1 expression during adalimumab treatment

The week-1 increase averaged +0.097 deposited array units in 15 people (two-sided 95% CI +0.017 to +0.177). This supports direction and weakens the +0.35 planning benchmark. Week 12 is missing.

## Scope and cohort

This Python check starts from the [GSE85034 family SOFT archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85034/soft/GSE85034_family.soft.gz) and [GPL10558 annotation](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz). Raw processing and the earlier [PSORT-D RNA-sequencing screen](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14509) are outside this run.

[Goldminz et al., trial methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5788701/) describe recruitment at Tufts Medical Center and serial target-lesion biopsies. [GSE85034](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85034) and the [subsequent analysis](https://pubmed.ncbi.nlm.nih.gov/27667537/) represent the same trial. The trial methods establish lesion origin at follow-up. GEO labels specify week and skin tissue.

Check study, platform, title, donor, visit, skin source, treatment and normalized VALUE metadata. Among 179 arrays omit 90 methotrexate arrays. Among 89 adalimumab arrays omit 15 nonlesional baseline samples and 30 week-2 or week-4 arrays. Retain 15 baseline/week-1 pairs and 14 baseline/week-1/week-16 triplets, totaling 44 arrays. Eligibility ignores response. No imputation is performed.

## Measurement and inference

The internal protocol used individual GSM SOFT tables. This release compares the 88 selected observations from the family archive to a fingerprint of the original GSM, donor, visit, probe, VALUE and detection p records. Both probes map to CX3CR1, Entrez 1524 and NM_001337. Preserve quantile-normalized units without further transformation.

| Probe | Detected at baseline | Week 1 | Week 16 | Week 1 minus baseline |
|---|---|---|---|---|
| ILMN_1745788 | 11/15 | 14/15 | 7/14 | +0.023 |
| ILMN_2088437 | 15/15 | 15/15 | 14/14 | +0.171 |

Require detection p < 0.05 in ≥8/15 arrays at each primary visit. Average eligible probes equally within person, retaining all measurements. One passing probe suffices. With none, the primary is blocked. Both passed. Interpretation at week 16 additionally requires ≥7/14 detections per selected probe.

For week 1 minus baseline, use a paired t interval and report directional p for increase (0.0105). Support requires a two-sided 95% lower bound above zero, a mean ≥0.35 and positive eligible probe means. An upper bound below 0.35 weakens the magnitude prediction. Other magnitudes remain inconclusive. The benchmark was transferred numerically without cross-platform calibration. The two-sided sign-flip sensitivity enumerates 32,768 donor sign patterns, counting absolute sums at least as large as observed within 1e−12 (p = 0.0132). This assumes symmetry under the null.

## Limits

The composite rose in 11/15 people, both probes in 7/15. The retrospective paired probe difference (second minus first) was +0.149 (95% CI −0.002 to +0.299). Evidence for a probe difference remains uncertain. [Full estimates](expected.json) include exploratory week-16 comparisons with week 1 (−0.107) and baseline (−0.009). Both composite intervals span zero. These estimates establish neither equivalence nor the week-12 trajectory. Probe and exploratory intervals have no multiplicity adjustment.

Bulk tissue mixes cell composition and within-cell changes. A treated-arm analysis cannot isolate the drug effect. A separate treatment-by-time contrast against the comparator and a fresh series with baseline, week-1 and week-12 biopsies would address different questions.

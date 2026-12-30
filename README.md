# The first week of CX3CR1 change in psoriasis

The week-one CX3CR1 increase recurred on a different assay. Its scale was uncalibrated against the original study, and the independent series had no week-12 measurement.

[Interactive article](https://synthoryai.github.io/cx3cr1-psoriasis-timing/) · [Methods and decisions](METHODS.md) · [Full verification runs](https://github.com/synthoryai/cx3cr1-psoriasis-timing/actions/workflows/verify.yml) · [CSV](docs/estimates.csv) · [JSON](docs/evidence.json)

## Study

We restricted the Tufts trial to adalimumab recipients in GSE85034. The primary score averaged two probes equally on the native normalized array scale for 15 paired donors. Fourteen had exploratory week-16 data.

In 15 recipients of adalimumab the two-probe mean rose by +0.097 normalized array units at week 1 (95% CI +0.017 to +0.177). Its upper bound was below the +0.35 planning value carried across platforms without calibration. Week 12 was unavailable. Both exploratory week-16 composite intervals in 14 people included zero.

The benchmark was carried across scales without calibration. The array cannot establish the RNA-sequencing magnitude. A treated-arm analysis cannot isolate a drug effect. At week 16 one probe met detection in only seven of 14 samples.

## Reproduce

**Processed-data reproduction** · 15 early pairs · 14 complete triplets

The run rebuilds the adalimumab arm of the Tufts study. The earlier PSORT-D discovery screen is outside this verification. Week 16 is exploratory and cannot replace week 12.

The starting inputs are GSE85034 sample measurements, detection data and metadata. [Manifest](inputs.json) · [Reference answers](expected.json) · [Study implementation](study.py)

Use 64-bit CPython 3.13.5. The example below uses Windows PowerShell.

```powershell
git clone https://github.com/synthoryai/cx3cr1-psoriasis-timing.git
cd cx3cr1-psoriasis-timing
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py
```

On Linux or macOS, use the same clone and directory, followed by

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r requirements.txt
.venv/bin/python reproduce.py
```

In an activated 3.13 environment the full command is `python reproduce.py`. Input transfer is 98.6 MB from public sources, plus the Python environment. Allow up to 2 GB of working disk space and 4 GB of available RAM as planning estimates. Runtime depends on download speed. Allow several minutes. No token or model API is required.

The command checks the inputs and calculates new results before reading out agreement. It compares keys, order, counts, categories and decisions exactly and uses absolute tolerance 1e-10 and relative tolerance 0 for floating-point estimates. It exits with a failure on drift. Field counts include metadata. They do not measure confidence in a biological conclusion.

Open `work/report/index.html` for your calculation and its CSV, JSON and verification receipt. Prior successful outputs are moved out of the current report on rerun. Downloaded files in `work/cache` are checked again before use. To run from empty storage use a new clone. The [published figure](https://synthoryai.github.io/cx3cr1-psoriasis-timing/) reads only the reviewed reference data at build time.

## Test and inspect

Run `python -m unittest -v` for offline regression tests and `python build_page.py` to rebuild the published page. Check `git diff --exit-code -- docs`. GitHub Actions performs the full calculation on a fresh runner and stores only aggregate outputs. Open a successful run to download its reproduction artifact and see the exact source revision.

## Interpretation

The composite rose in 11 of 15 people, but both probes rose in only seven. Mean probe changes were +0.023 and +0.171. The paired difference was +0.149 (exploratory 95% CI −0.002 to +0.299). Different individual significance results do not prove a probe difference.

Compare changes between treatment arms and use a new series sampled at baseline, week 1 and week 12 with interpretable cell-specific measurements.

Synthory conducted a secondary analysis with internal AI review. The numerical check does not validate the upstream research process or establish a clinical decision rule. Original investigators and data providers retain credit for the studies linked below. Follow each provider’s terms for access and reuse.

- [Prior evidence for CX3CR1 in psoriasis lesions](https://pmc.ncbi.nlm.nih.gov/articles/PMC5179238/)
- [PSORT · serial biopsies and adalimumab treatment](https://www.nature.com/articles/s43856-025-01325-4)
- [E-MTAB-14509 · PSORT discovery series](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14509)
- [Tufts · adalimumab and methotrexate trial](https://pubmed.ncbi.nlm.nih.gov/25946554/)
- [Trial array study · biopsy timing and expression profiles](https://pubmed.ncbi.nlm.nih.gov/27667537/)
- [GSE85034 · Tufts trial · array deposit and sampling visits](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85034)
- [GPL10558 · Illumina HumanHT-12 v4 · probe identifiers](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10558)

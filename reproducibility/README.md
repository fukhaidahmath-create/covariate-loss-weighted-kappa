# Covariate-dependent loss-weighted kappa (CLWK)

**Research reproducibility materials — proposed release v1.4.0 (not yet published).**

Associated manuscript: *Covariate-Dependent Loss-Weighted Kappa for Comparing Paired Binary Diagnostic Tests: Orthogonal Estimation and Policy-Robust Dominance*, Ismail Radi Ismail Fkhadah and José Antonio Roldán-Nofuentes. Author approval and software/data licensing review are required before public deposition. Historical public release: [Zenodo v1.3.0](https://doi.org/10.5281/zenodo.23628904); [GitHub](https://github.com/fukhaidahmath-create/covariate-loss-weighted-kappa). The historical DOI does not identify this new candidate.

## What is included

- `code/R/`: seven original R programs, the two additional analysis drivers, and an optional restricted replay driver. Scientific filenames are byte-identical copies of the original sources. The optional restricted driver is not separately runtime-tested in R.
- `code/Python/`: historical prevalence-by-loss-weight simulation, population-correlation integration, independent implementation and supporting checks. The original binary-covariate experiment used 400 datasets per sample-size/prevalence pair (14,400 independent datasets, 129,600 policy evaluations, 324 cells), seed 20261019. R is the main analysis environment.
- `inputs/`: prepared datasets and two input archives for the supplementary R workflows; these archives contain their required original internal paths and minimal compatibility metadata, not the private report or responses.
- `archives/`: five scientifically named archives which restore the complete frozen computational record, including historical and supplementary outputs, figures, code, verification, original documentation and checksums. Original internal names are retained deliberately to preserve executable paths and provenance.
- `documentation/`: provenance, conditional dependence, scientific limitations, source crosswalk, source map and original historical software license. No new blanket license is asserted.

## Quick verification (no R simulation needed)

From this folder, with Python 3.13.5 (the recorded verification environment):

```sh
python -m pip install -r requirements.txt
python restore_computational_record.py --out restored_computational_record
python restored_computational_record/verification/verify_package.py
```

The restore script reconstructs the exact original archived tree and verifies every archived file against its original SHA-256 manifest. The second script recomputes selected numerical summaries from preserved results. The scientific aliases are not a replacement for the original executable tree. The full original R replay instructions, legacy requirements and original seed policies are in `restored_computational_record/EXECUTION_ORDER.md` and `restored_computational_record/historical_v19/README.md`. Follow the original relative paths when replaying historical programs; some historical scripts refer to other files by their original names. Optional artwork may require Pillow (see historical requirements).

## Historical Python simulation

```sh
python code/Python/prevalence_loss_weight_simulation.py --out replay/prevalence_loss_weight --reps 400 --seed 20261019
python restored_computational_record/verification/verify_package.py --compare-grid replay/prevalence_loss_weight
```

The historical and independent R binary-covariate grids have different conditional joint distributions; they are complementary, not interchangeable. See the dependence note. The correlation integration script is deterministic; run it in a writable copy if needed (it retains its original output filename).

## Supplementary R analyses

Recorded R version 4.5.1, brglm2 1.1.1. Historical R also uses splines, readxl and nnet. Use a new RStudio session and install required packages (`install.packages(c('brglm2','readxl','nnet'))` if absent). To replay only completed initial scientific stages, open and source `code/R/replay_completed_supplementary_analyses.R`, then select `inputs/supplementary_validation_inputs.zip` when prompted. This restricted launcher was derived from the initial driver and has not been independently runtime-tested. For the full original initial driver use `code/R/supplementary_validation_and_sensitivity.R`; it also requests costly or superseded stages, not all of which were completed. To replay the four completed focused stages, open and source `code/R/focused_inference_and_bootstrap_validation.R` and select `inputs/focused_validation_inputs.zip`. Use fresh output directories; do not mix checkpoints with the original private execution. Original scripts may display old file labels and generate original output filenames; select the scientifically renamed input archive specified here. No algorithms or random seeds were changed to rename the files.

Existing outputs are sufficient for review; no expensive rerun is required solely to prepare this release. The initial execution completed 01–10 (07 was smoke, not scientific evidence), 11 was interrupted, 12–14 were not run. The focused execution completed four stages. Some simulations have summary-level evidence only. The local bootstrap study is exploratory. Numerical verification is not independent proof of all theorems or universal calibration.

## Data and licensing

UCI Cervical Cancer (Risk Factors): https://doi.org/10.24432/C5Z310. UCI Heart Disease: https://doi.org/10.24432/C52P4X. Categorical example: published aggregate counts (Roldán-Nofuentes and Regad, 2025), not original patient records. See `documentation/Data_Provenance.md`. Historical MIT license applies to the historical code; third-party data and new software require separate review. Do not publish until rights, metadata, and coauthor approval are confirmed. Do not upload manuscript review materials. No public DOI has been assigned to this package.

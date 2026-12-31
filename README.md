# TF–Nucleosome Binding Mode Prediction Pipeline

A reproducible R pipeline for predicting transcription factor (TF)–nucleosome binding modes from protein full sequences.

The repository contains two sequential scripts:

| Stage | Script | Purpose |
|---|---|---|
| Step 1 | `step1_feature_extraction_from_protein_sequences.R` | Extract 41 multi-view feature sets from protein sequences |
| Step 2 | `step2_two_stage_feature_selection_and_merging_model_proteinFullSequence.R` | Two-stage feature selection + penalized logistic regression with nested cross-validation |

---

## Table of Contents

- [Overview](#overview)
- [Repository Structure](#repository-structure)
- [Requirements](#requirements)
- [Input Data](#input-data)
- [Step 1 — Feature Extraction](#step-1--feature-extraction)
- [Step 2 — Two-Stage Feature Selection and Merging Model](#step-2--two-stage-feature-selection-and-merging-model)
- [Output Files](#output-files)
- [Running the Full Pipeline](#running-the-full-pipeline)
- [Reproducibility](#reproducibility)
- [Data Leakage Control](#data-leakage-control)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)
- [Contact](#contact)
- [License](#license)

---

## Overview

This pipeline integrates heterogeneous protein-sequence features — composition, autocorrelation, amino-acid descriptor-database scales, and PSI-BLAST-derived PSSM profile features — to predict multiple binary TF–nucleosome binding mode phenotypes.

Step 1 reads a FASTA file of TF protein sequences and produces 41 feature sets, one per `.txt` file, under `featureInput/`.

Step 2 loads all feature sets, aligns them with binding-mode labels, and runs a strictly nested cross-validation procedure with within-fold feature selection. Selected features from all feature sets are merged into a joint feature space `S_all`, on which a penalized logistic regression model is trained. Multiple classification metrics (AUC, AUPRC, sensitivity, specificity, accuracy, F-measure, MCC) and diagnostic plots (ROC, PR curves) are produced.

### Supported phenotypes

Step 2 currently processes the following binary TF–nucleosome binding mode phenotypes (defined in `bindMode`):

- `End.preference`
- `Periodic.preference`
- `Nucleosome.stability`

Other endpoints present in `multi.label.txt` are not processed unless explicitly added to `bindMode`.

---

## Repository Structure

```
.
├── step1_feature_extraction_from_protein_sequences.R
├── step2_two_stage_feature_selection_and_merging_model_proteinFullSequence.R
├── output_sequences_DBD.fasta          # TF protein sequences (FASTA)
├── multi.label.txt                     # TF–nucleosome binding mode labels
├── swissprot/                          # Local PSI-BLAST protein database
│   ├── swissprot.pin
│   ├── swissprot.phr
│   ├── swissprot.psq
│   └── ...
├── reference/                          # Reference tables (not feature sets)
│   ├── AAindex2025.txt
│   └── AAindex2025_data.txt
└── featureInput/                       # 41 feature-set files (Step 1 output)
    ├── extractProtFP_TF.txt
    ├── extractDescScales_AATopo_TF.txt
    ├── extractDescScales_AAMolProp_TF.txt
    ├── ...
    ├── extractPSSMAcclag10_TF.txt
    ├── extractPSSMmean_TF.txt
    └── extractPSSMsd_TF.txt
```

---

## Requirements

### R

R ≥ 4.0 recommended.

```r
install.packages(c("protr", "caret", "pROC", "glmnet", "PRROC"))
```

### External tools (Step 1 only, PSSM-related features)

- NCBI BLAST+ including `makeblastdb` and `psiblast`
- A local PSI-BLAST protein database (e.g. Swiss-Prot)

BLAST+ must be on the system `PATH`, or its executable paths must be passed to `protr::extractPSSM()` via `psiblast.path` and `makeblastdb.path`.

---

## Input Data

### `output_sequences_DBD.fasta`

TF protein sequences in FASTA format. Sequences that fail `protr::protcheck` (i.e. containing non-standard amino acids) are automatically removed in Step 1.

### `multi.label.txt`

Tab-separated label file with:

- header row required,
- sample IDs as row names,
- one or more TF–nucleosome binding mode columns.

The current Step 2 script supports the following label values for `Nucleosome.stability`:

```
Stabilizer    -> Yes
Destabilizer  -> No
```

For the other phenotypes (`End.preference`, `Periodic.preference`), the script expects the values to already be `Yes` / `No` in `multi.label.txt`.

Only samples present in all feature sets and in `multi.label.txt` are used.

### `featureInput/*.txt`

Each `.txt` file is one feature set:

- tab-separated,
- header required,
- first column = sample IDs (row names),
- rows = samples, columns = features.

Step 2 automatically:

- removes any column containing `NA`,
- removes a column named `nucleosome_binding_status` if present,
- prefixes feature names with the feature-set name:
  `<featureSetName>___<originalFeatureName>`,
- writes the mapping table to `feature_name_mapping.txt`.

---

## Step 1 — Feature Extraction

Script: `step1_feature_extraction_from_protein_sequences.R`

### Purpose

Reads `output_sequences_DBD.fasta`, filters invalid sequences with `protr::protcheck`, and writes 41 feature sets into `featureInput/`. Each output file follows the naming convention:

```
featureInput/<FeatureSetName>_TF.txt
```

### The 41 Feature Sets

| Group | Count | Names |
|---|---:|---|
| ProtFP (AAindex principal components + autocorrelation) | 1 | `extractProtFP` |
| DescScales (amino-acid descriptor databases) | 23 | `extractDescScales_AATopo`, `AAMolProp`, `AAGeom`, `AAConn`, `AAEdgeAdj`, `AAInfo`, `AAMOE2D`, `AAMOE3D`, `AAWalk`, `AAWHIM`, `AAACF`, `AABurden`, `AACPSA`, `AADescAll`, `AA2DACOR`, `AA3DMoRSE`, `AAConst`, `AAEigIdx`, `AAFGC`, `AAGETAWAY`, `AARandic`, `AARDF`, `AATopoChg` |
| Sequence composition / autocorrelation | 14 | `extractAAC`, `extractDC`, `extractTC`, `extractMoreauBroto`, `extractMoran`, `extractGeary`, `extractCTDC`, `extractCTDT`, `extractCTDD`, `extractCTriad`, `extractSOCN`, `extractQSO`, `extractPAAC`, `extractAPAAC` |
| PSSM-based | 3 | `extractPSSMAcclag10`, `extractPSSMmean`, `extractPSSMsd` |

Total: 1 + 23 + 14 + 3 = 41.

### Feature Parameter Notes

- `extractProtFP`: `index = 1:531`, `pc = 10`, `lag = 5`.
- All `extractDescScales_*`: `index = NULL`, `pc = 10`, `lag = 5`.
- PSSM-derived features:
  - `extractPSSMAcclag10`: `extractPSSMAcc(lag = 10)`.
  - `extractPSSMmean`: row mean of the PSSM.
  - `extractPSSMsd`: row standard deviation of the PSSM.
- Variable-length PSSM profiles (`extractPSSMFeature`) are intentionally omitted, as sequence lengths differ across samples and the resulting vectors are not directly comparable.

### PSSM Setup

PSI-BLAST is required for the 3 PSSM feature sets. Skip section D of the script if only the other 38 sets are needed.

1. Build a BLAST protein database (e.g. from Swiss-Prot):

   ```bash
   makeblastdb -in swissprot \
       -input_type fasta -dbtype prot \
       -title swissprot \
       -out swissprot/swissprot
   ```

2. Set `pssm_db_path` in the script to the database prefix (without extension):

   ```r
   pssm_db_path <- "swissprot/swissprot"
   ```

3. Ensure `psiblast` and `makeblastdb` are on `PATH`. Otherwise pass their executable paths explicitly to `protr::extractPSSM()` via `psiblast.path` and `makeblastdb.path`.

PSI-BLAST for many TF sequences can take minutes to hours.

### Reference Tables

The AAindex reference tables are written to `reference/`:

```
reference/AAindex2025.txt
reference/AAindex2025_data.txt
```

They are deliberately placed outside `featureInput/`, because Step 2 reads every `*.txt` file in `featureInput/` as a feature set.

### Configuration

Top-level variables in Step 1:

| Variable | Default | Description |
|---|---|---|
| `fasta_file` | `"output_sequences_DBD.fasta"` | Input FASTA of TF sequences |
| `out_dir` | `"featureInput"` | Output directory for feature sets |
| `ref_dir` | `"reference"` | Output directory for reference tables |
| `pssm_db_path` | `"swissprot/swissprot"` | PSI-BLAST database prefix |
| `pssm_lag` | `10` | Lag for `extractPSSMAcc` |

### Running Step 1

```bash
Rscript step1_feature_extraction_from_protein_sequences.R
```

---

## Step 2 — Two-Stage Feature Selection and Merging Model

Script: `step2_two_stage_feature_selection_and_merging_model_proteinFullSequence.R`

### Pipeline Summary

For each binary TF–nucleosome binding mode in `bindMode`:

1. Load all feature sets from `featureInput/`, harmonize sample IDs with `multi.label.txt`.
2. Build stratified outer 10-fold CV splits (by class).
3. For each outer fold, within the outer training set:
   - Build inner 10-fold CV splits (by class).
   - For each feature set:
     1. Standardize using outer training mean/sd (or min/max).
     2. Stage 1 (optional): Welch t-test pre-filter — keep top-`pre_filter_topK` features by p-value.
     3. Inner CV to select λ (`cv.glmnet`, `type.measure = "auc"`).
     4. Refit LASSO on the full outer training set with the selected λ.
     5. Stage 2 (optional): Keep top-`lasso_topN` features by `|coef|`.
     6. Store the selected subset `S_f`.
   - Merge: `S_all = ∪ S_f` (after intersecting with available feature names).
   - Tune λ on `S_all` with the same inner folds.
   - Estimate the classification threshold as the median of inner-fold Youden-optimal thresholds.
   - Fit the final penalized logistic regression model on the outer training set.
   - Predict on the outer test set.
4. Aggregate metrics per-fold and across all outer test samples.
5. Write outputs (metrics, predictions, ROC/PR curves, selected features, lambdas).

### Configuration

Top-level parameters in Step 2:

| Parameter | Default | Description |
|---|---:|---|
| `scale_method` | `"zscore"` | `"zscore"` or `"minmax"` |
| `use_pre_filter` | `TRUE` | Enable within-fold Welch t-test pre-filtering |
| `pre_filter_topK` | `100` | Top-K features retained by pre-filtering |
| `use_lasso_topN` | `TRUE` | Enable top-N selection by absolute LASSO coefficient |
| `lasso_topN` | `20` | Max features contributed per feature set |
| `penalty_alpha` | `1` | Elastic-net alpha for the final model (1 = LASSO, 0 = Ridge) |

### Phenotypes (`bindMode`)

```r
bindMode <- c("End.preference", "Periodic.preference", "Nucleosome.stability")
```

A TF–nucleosome binding mode phenotype is skipped if:

- positive or negative class has fewer than 20 samples, or
- any outer-fold test split contains fewer than 2 samples of either class, or
- any outer-fold training set contains fewer than 10 samples of either class, or
- inner training split contains fewer than 10 samples of either class, or
- all outer folds turn out to be invalid for that phenotype.

Skipped phenotypes are recorded in `skipped_k` and summarized at the end of the run.

### Running Step 2

```bash
Rscript step2_two_stage_feature_selection_and_merging_model_proteinFullSequence.R
```

Must be run from the project root (so that `featureInput/` and `multi.label.txt` resolve correctly).

---

## Output Files

Output filenames include a suffix summarizing the enabled improvements. For example, with `scale_method = "zscore"`, `use_pre_filter = TRUE` (`pre_filter_topK = 100`), and `use_lasso_topN = TRUE` (`lasso_topN = 20`):

```
_zscore_pf100_ln20
```

For each TF–nucleosome binding mode phenotype `<bindMode>` processed:

| File | Content |
|---|---|
| `feature_name_mapping.txt` | Global mapping: `featureSet___originalName` → `originalName` |
| `selectedFeatureSets_LASSO_finalResult_averagePrediction_<bindMode><suffix>.txt` | Per-fold metrics (one row per valid outer fold) + final mean row |
| `selectedFeatureSets_LASSO_finalResult_samplePrediction_<bindMode><suffix>.txt` | Per-sample predicted probability, true label, predicted class, threshold |
| `selectedFeatureSets_LASSO_finalResult_integratedPrediction_<bindMode><suffix>.txt` | Integrated metrics computed over all outer-fold test samples |
| `selectedFeatureSets_LASSO_ROC_integratedPrediction_<bindMode><suffix>.pdf` | ROC curve for integrated predictions |
| `selectedFeatureSets_LASSO_PRC_integratedPrediction_<bindMode><suffix>.pdf` | Precision–recall curve for integrated predictions |
| `selectedFeatureSets_LASSO_S_all_<bindMode><suffix>.txt` | Selected `S_all` features per outer fold (with original names) |
| `selectedFeatureSets_LASSO_lambda_<bindMode><suffix>.txt` | Optimal λ per outer fold |

### Metrics

| Metric | Definition |
|---|---|
| `AUC` | Area under the ROC curve |
| `AUPRC` | Area under the precision–recall curve |
| `SE` | Sensitivity / recall |
| `SP` | Specificity |
| `ACC` | Accuracy |
| `Fmeasure` | Harmonic mean of PPV and SE |
| `MCC` | Matthews correlation coefficient |

The metric block written per fold and per integrated result always includes all seven metrics.

---

## Running the Full Pipeline

```bash
# 1. Prepare inputs
#    - output_sequences_DBD.fasta   (TF protein sequences)
#    - multi.label.txt              (TF–nucleosome binding mode labels)
#    - swissprot/                   (PSI-BLAST database; only needed for PSSM features)

# 2. Extract features (writes 41 files into featureInput/)
Rscript step1_feature_extraction_from_protein_sequences.R

# 3. Train and evaluate models (writes results for each phenotype in bindMode)
Rscript step2_two_stage_feature_selection_and_merging_model_proteinFullSequence.R
```

After Step 2 completes:

- per-phenotype result files appear in the working directory,
- `feature_name_mapping.txt` is generated,
- the console shows a summary of written files and skipped phenotypes.

---

## Reproducibility

- Outer folds: `set.seed(2)` before `caret::createFolds` (stratified by class).
- Inner folds: `set.seed(1000 + i)` for the `i`-th outer fold.
- Feature extraction: deterministic given the FASTA input and `protr` version.
- PSSM features: deterministic given the FASTA input, BLAST+ version, and database.

For full reproducibility, record:

- R version,
- `protr`, `caret`, `pROC`, `glmnet`, `PRROC` versions,
- BLAST+ version,
- the exact Swiss-Prot (or other) database release used for PSSM generation.

---

## Data Leakage Control

All supervised preprocessing and selection steps are restricted to outer training folds:

- Standardization statistics (mean/sd or min/max) are computed on the outer training set only.
- Welch t-test pre-filtering uses the outer training set only.
- LASSO λ selection uses inner CV within the outer training set.
- LASSO `|coef|` top-N ranking uses the outer training fit only.
- Threshold estimation uses inner CV predictions (`cv.glmnet` `fit.preval`) only.
- The outer test fold is used only for final prediction and evaluation.

---

## Troubleshooting

`没有找到特征文件` / `No feature files found` in Step 2  
→ Ensure `featureInput/` exists and contains `*_TF.txt` files. Do not place AAindex reference tables there; they must live under `reference/`.

`cv.glmnet 失败` / `cv.glmnet failed`  
→ Usually indicates a degenerate feature matrix (constant columns, single class in a fold, or all-`NA` column). Check the upstream feature set.

`SKIP outer fold: S_all 为空` / `S_all is empty`  
→ LASSO selected no features in any feature set for this fold. Consider relaxing `pre_filter_topK`, `lasso_topN`, or the λ grid.

PSSM extraction fails or is very slow  
→ Verify `makeblastdb` and `psiblast` are on `PATH`, and `pssm_db_path` points to the correct database prefix. PSI-BLAST on large inputs can take hours; run it in the background.

Phenotype is skipped  
→ The endpoint likely has too few positive or negative TF sequences, or fold sizes fall below the minimum thresholds. See `skipped_k` in the summary output.

---

## Citation

If you use this pipeline in your research, please cite:

> Sequence-Based Prediction of Transcription Factor-Nucleosome Interaction Modes

Please update this section with the full author list, journal, year, and DOI once the manuscript is published.

---

## Contact

For questions, bug reports, or collaboration inquiries, please contact:

Email: [gqliu1010@163.com](mailto:gqliu1010@163.com)

---

## License

No license file is included. 

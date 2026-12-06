# Contralateral DTI-ALPS index and overall survival in IDH-wildtype glioblastoma

Code, amendments to the analysis plan and aggregate results of the study "Contralateral DTI-ALPS index and overall survival in IDH-wildtype glioblastoma: a pre-specified re-analysis of two public cohorts".

The analysis plan was registered on the Open Science Framework on 15 November 2026 (https://osf.io/xd98b). The specification, the data dictionary and the original dated amendments, with their RFC 3161 time-stamps, are in the associated project (https://osf.io/nwt6f).

## Contents

| Folder or file | Content |
|---|---|
| `imaging/` | Separation of baseline and outcome data, image processing, DTI-ALPS index, exposure tables, Figure 1 |
| `imaging_independent/` | Second implementation of the image measurements and its comparison with the first |
| `survival/` | Survival analysis (R), tables and figures |
| `survival_independent/` | Second implementation of the survival analysis (Python) and its comparison with the first |
| `results/` | Aggregate results, tables and figures |
| `amendments.md` | Amendments to the analysis plan and specification of the exploratory analysis |

No individual patient data are included.

## Data

Both cohorts are available from The Cancer Imaging Archive under a CC BY 4.0 licence:

- UCSF-PDGM, version 5: https://doi.org/10.7937/tcia.bdgf-8v37
- UPENN-GBM, version 2: https://doi.org/10.7937/TCIA.709X-DN49

The scripts read the folder given by the environment variable `DATA_ROOT`, arranged as follows (`<id>` is the patient identifier, for example `UCSF-PDGM-0000` or `UPENN-GBM-00000`):

```
UCSF-PDGM/
  clinical/raw/UCSF-PDGM-metadata_v5.csv
  meta/bval_v4/UCSF-PDGM_DTI.bval
  meta/pilot_ids.txt
  raw/<id>/<id>_DTI_eddy_noreg.nii.gz
  raw/<id>/<id>_DTI_eddy.eddy_rotated_bvecs
  raw/<id>/<id>_DTI_eddy_FA.nii.gz
  raw/<id>/<id>_tumor_segmentation.nii.gz
UPENN-GBM/
  clinical/raw/UPENN-GBM_clinical_info_v2.1.csv
  meta/UPENN-GBM_data_availability.csv
  meta/nbia_getSeries_UPENN-GBM.json
  nifti_tcia/<id>/<id>_11_DTI_FA.nii.gz
  nifti_tcia/<id>/<id>_11_segm.nii.gz
  nifti_tcia/<id>/<id>_11_automated_approx_segm.nii.gz
```

`nbia_getSeries_UPENN-GBM.json` is the answer of the TCIA service `getSeries` for the collection UPENN-GBM. `pilot_ids.txt` lists the pilot patients, one per line; the file must exist but can be empty when the whole cohort is processed (`touch $DATA_ROOT/UCSF-PDGM/meta/pilot_ids.txt`). For UPENN-GBM it is written by `01_download_upenn_dicom.py`, which also selects and downloads the diffusion series (DICOM). The files in `nifti_tcia/` are the FA maps and tumour segmentations released with the collection in NIfTI format and are downloaded separately.

## Software

FSL 6.0.7.23; fsl-eddy 2111.0 for the eddy-current correction of UPENN-GBM; the Python packages in `environment.yml`; R 4.5.3 with survival 3.8-6, ggplot2 4.0.2, patchwork 1.3.2, gt 1.3.0, gtsummary 2.6.1 and scales 1.4.0.

```
conda env create -f environment.yml
conda activate dti-alps
export DATA_ROOT=/path/to/data
export FSLDIR=/path/to/fsl
export FSLOUTPUTTYPE=NIFTI_GZ
export PATH=$PATH:$FSLDIR/share/fsl/bin
export OMP_NUM_THREADS=1
export ALPS_EDDY=/path/to/fsl-eddy-2111.0/bin/eddy_cpu
```

## Order of the analysis

All commands are run from the main folder of the repository. `COHORT` is `UCSF-PDGM` or `UPENN-GBM`.

Image processing and exposure tables:

```
python imaging/00_split_clinical.py split --cohort COHORT
python imaging/01_download_upenn_dicom.py
python imaging/run_cohort.py --cohort COHORT --ids all
python imaging/16_check_alignment.py --cohort COHORT
python imaging/14_collect.py --cohort COHORT
python imaging_independent/independent_measure.py --cohort COHORT --all
python imaging_independent/independent_compare.py --cohort COHORT
```

`00_split_clinical.py split` moves the clinical table into a read-only archive and leaves a table of baseline variables. `python imaging/15_rotation_test.py --cohort COHORT --pid ID` repeats the processing of one patient after rotating the images.

Checks on simulated outcomes, before the outcomes are opened:

```
Rscript survival/01_shared_random.R
Rscript survival/02_controls_before_unsealing.R
```

Outcomes, opened only for an exposure table whose SHA-256 is in the manifest:

```
shasum -a 256 $DATA_ROOT/*/exposure_UCSF-PDGM.csv $DATA_ROOT/*/exposure_UPENN-GBM.csv > manifest.txt
python imaging/00_split_clinical.py unseal --cohort COHORT --manifest manifest.txt --reason "analysis"
```

Survival analysis, tables and figures:

```
Rscript survival/01_shared_random.R
Rscript survival/03_analysis.R
Rscript survival/04_tables_figures.R
Rscript survival/05_exploratory_nonlinearity.R check
Rscript survival/05_exploratory_nonlinearity.R run
python survival_independent/survival_independent.py
python survival_independent/exploratory_nonlinearity_independent.py
python survival_independent/compare_results.py
python survival_independent/compare_exploratory.py
python imaging/17_figure1.py --lowercase --dpi 600
```

SHA-256 of the exposure tables analysed in the study:

```
1aa9d0eaa3d31cbee60554158c7e70cbda34bf900d547d3648dc244019e97e92  exposure_UCSF-PDGM.csv
38c27b3e63fb5969f924b57f6a4edbc6ef041b7a694877f733eb39de6f97c05a  exposure_UPENN-GBM.csv
```

## Results and the article

| Article | File |
|---|---|
| Table 1 | `results/survival/tables/table1.csv` |
| Table 2 | `results/survival/tables/table2.csv` |
| Table 3 | `results/survival/tables/table3.csv` |
| Supplementary Table S3 | `results/survival/tables/table_s3.csv` |
| Supplementary Table S5 | `results/survival/tables/table4.csv` |
| Figure 1 | `results/figures/figure1` |
| Figure 2 | `results/figures/figure2` (written by `04_tables_figures.R` as `figure4_km_thirds`) |
| Supplementary Figure S1 | `results/figures/figureS1` (written as `figure2_specification_curve`) |
| Supplementary Figure S2 | `results/figures/figureS2` (written as `figure3_cutoff_scan`) |
| All estimates, first implementation | `results/survival/results_main.csv` |
| All estimates, second implementation | `results/survival_independent/results_independent.csv` |
| Checks on simulated outcomes | `results/survival/controls.csv`, `results/survival/exploratory_nonlinearity_check.csv` |
| Exploratory analysis (not registered) | `results/survival/exploratory_nonlinearity.csv` |

In the result files, Q1 to Q5 are the five questions of the article, ROB the robustness checks and S0 the primary model; `loghr` and `se` are the log hazard ratio and its standard error.

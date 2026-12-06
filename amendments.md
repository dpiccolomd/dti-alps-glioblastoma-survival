# Amendments to the analysis plan

The analysis plan was registered on the Open Science Framework (https://osf.io/xd98b) on 15 November 2026. Its detailed version, the specification, was time-stamped on the same day at 11:25 UTC and is in the associated project (https://osf.io/nwt6f), with the original dated record of the amendments. Section numbers below refer to the specification. This file gives every amendment with its reason and its effect, edited for publication from that record. The numbering of amendments and items is that of the record and of Supplementary Table S2 of the article.

All seven amendments were written before any outcome was unsealed. Time-stamps (RFC 3161, two authorities): amendments 1 to 4, with parts A and B of amendment 2, 15 November 2026, 17:12 UTC; part C of amendment 2 and amendment 5, 16 November 2026, 03:38 UTC; amendment 6, 16 November 2026, 07:12 UTC; amendment 7, 17 November 2026, 10:37 UTC, together with the exposure tables. The outcomes were merged on 17 November 2026 at 11:19 UTC.

## Amendment 1. Points the specification left open in the survival analysis (15 November 2026)

None of these items changes a question, an exposure, a population or a model family. No estimate existed when they were written. Items that change what is computed are marked **change**.

1. **Complete covariates.** Age, sex, resection and the two volumes exist for every processed, clinically eligible patient. A patient lacking one is not in the primary population.
2. **Standard deviation.** The sample SD (denominator n − 1).
3. **Table 2, covariates.** The covariate hazard ratios of a cohort come from that cohort's own S0 model. Units: age per 10 years; male versus female; gross-total versus subtotal resection; core and oedema per doubling of (volume + 1 mL).
4. **Question 1.** The limits 0.85 and 1.18 are included. If the minimum-size rule of section 5 applies, the result is "descriptive".
5. **Question 4, candidate cut-offs.** The 20th and 80th percentiles are computed by linear interpolation between order statistics (R type 7) and are included. Ties for the smallest P value go to the smallest cut-off. The scan uses the standardised exposure; the cut-off is reported in index units.
6. **Question 4, corrected P value (change).** It is (1 + number of permutations whose smallest P value is at most the observed one) / (B + 1), as for question 2, so that it cannot be 0.
7. **Question 4, cross-validated estimate (change).** The median is taken over the 20 log hazard ratios and then exponentiated.
8. **Question 4, median split.** High means above the cohort median of the S0 exposure in the patients of the model; the P value is from the likelihood-ratio test.
9. **Question 3.** Medians and means are computed in each model's own patients, after that paper's exclusion. Kim: low means not above the mean, with high as reference; "no lesion voxel inside any of the four spheres" means a bilateral distance to the lesion greater than 0. Christodoulou: all four spheres 5 mm or more from the lesion; whole-lesion volume enters as its natural logarithm; the estimate is given per 1 SD higher and per 1 SD lower index; agreement with the published range 0.90 to 0.93 is the distance to its nearer end. Hagiwara: enhancing volume in mL, untransformed. Age enters per 10 years in every repeated analysis.
10. **Question 5.** All four rows are fitted on the same patients: the primary population with a valid contralateral control index. FA and MD of the ALPS spheres enter untransformed, with cohort-specific coefficients; only the index term of row (b) is reported.
11. **Proportional hazards (change).** Instead of a Schoenfeld-residual test followed by a conditional split, the split is always reported: follow-up is divided at 365.25 days from each cohort's time origin, the S0 model is fitted with one index coefficient before and one after that time, and the difference between the two is tested (Wald test, joint covariance). This is the quantity the specification asked for when the test was positive, it reads directly in clinical units, and it can be computed identically in both implementations; the Schoenfeld test has no equivalent in the library of the second implementation.
12. **Checks on simulated outcomes.** The test of question 2 uses the first 200 permutations of the shared file. The volumes are log2(volume + 1), standardised within cohort over the primary population. The censoring time is the ⌈f × n⌉-th ordered simulated time, f being 0.60 (UCSF-PDGM) or 0.95 (UPENN-GBM). Seeds: 20261115 + i for the negative control and 20261115 + 100000 + i for the positive control, i = 1 to 200.
13. **Distances to the lesion** are never missing for a processed patient.
14. **Names of the rows** of the result files are fixed in the data dictionary.

## Amendment 2. Points fixed by the pilot (15 November 2026)

### Part A

1. **Phase-encoding axis of UPENN-GBM for eddy.** The axis recorded in each scan's DICOM header (tag 0018,1312) is used. The vendor's private header, which would confirm it, was removed by de-identification. Of the first 44 series, 41 were antero-posterior and 3 left–right. The header was tested by aligning the b = 0 image rigidly to the patient's T2 image and deforming it along one axis at a time: in the 8 scans in which the rigid alignment succeeded, the axis that brought the two images closer was that of the header (6 of 6 antero-posterior, 2 of 2 left–right; in the latter the margin was small, with gains in correlation of 0.092 against 0.086 and 0.064 against 0.053). The polarity is unknown and is not needed without a field map. Effect on numbers: none.
2. **Tumour labels of UCSF-PDGM.** Labels 1, 2 and 4 only, in all 20 pilot patients, as assumed.
3. **Registration settings.** Unchanged. The pilot results first reported under this item were withdrawn by amendment 5, because the tumour labels were misplaced in most patients.

### Part B

4. **Build of eddy for UPENN-GBM.** fsl-eddy 2111.0 (the eddy of FSL 6.0.6) is used because of computing time; every other FSL tool is that of version 6.0.7.23. One scan was corrected with both builds (five iterations with the newer, two with the older): the correlation of the corrected images inside the brain was 0.9996 per volume (minimum 0.9956), the rotated gradient vectors agreed within 0.1°, and the movement estimates differed by at most 0.11 mm. All UPENN-GBM scans were corrected with the one build; six scans already started with the newer one were redone. Effect on numbers: none.
5. **Source of the UPENN-GBM diffusion series.** The NCI Imaging Data Commons mirror of the TCIA collection is used because of download speed; the 118 series already obtained from TCIA were kept. One series obtained from both sources was identical in all 93 images. Effect on numbers: none.

### Part C

6. **JPEG 2000 compression.** Of the 414 UPENN-GBM series, 23 are stored with lossless JPEG 2000 compression, which the dcm2niix build in use cannot read. They are decoded to uncompressed pixels before conversion. All 1,818 files were decoded with three decoders, with identical pixels. Effect on numbers: none on scans already processed; 23 scans that would have been lost are processed.

## Amendment 3. Low signals in the tensor fit (15 November 2026)

The comparison of the two image implementations in 75 UCSF-PDGM patients met every criterion of section 9 (intraclass correlation 0.998), but in 4 patients the primary index differed by 1.6% to 3.3%, and 4 of 900 spheres had a different validity. The cause was a rule the specification did not state: how diffusion-weighted signals at or below zero enter the logarithm.

**Rule** (that of `dtifit`). The log-linear fit is done twice in each voxel. In the first pass a signal at or below zero enters with log-signal 0, which gives a first estimate of the non-diffusion-weighted signal S0; if that estimate is smaller than the voxel's mean signal, the voxel's largest signal is used instead. In the second pass, which gives the tensor, every signal below 1% of S0 is replaced by 1% of S0.

Effect on numbers: none in the main pipeline. The second implementation adopts the rule.

## Amendment 4. Published analyses of question 3 (15 November 2026)

The specification repeats each published analysis whose full text states its choices. Three further full texts became available after it had been time-stamped.

- **a. Added: Aygün, UPENN-GBM.** Contralateral index, radius 2.5 mm, not reoriented, continuous. Covariates: age, sex, core volume in mL (untransformed), resection. Two terms, as published: per 1 unit of the index (0.405, 0.227–0.725) and per 1 SD (0.758, 0.634–0.906); for the second our own SD is used. The manual placement of the regions is not repeated.
- **b. Not added: Wang.** Its survival analysis uses the absolute left–right difference of the index, split at the median, in UCSF-PDGM patients aged 18 to 65 including IDH-mutant tumours, and in UPENN-GBM an unlisted random 59 of 400 patients. Neither the samples nor the covariates can be reconstructed in our population.
- **c. Not added: Li.** Its hazard ratios are for 437 gliomas of grades 2 to 4 with both IDH states. The paper gives no estimate for IDH-wildtype glioblastoma alone.

Effect on numbers: two more rows in Table 3.

## Amendment 5. Alignment that carries the tumour labels into the diffusion scan (16 November 2026)

**Error.** Step 3 of section 2 aligns each patient's FA map with the FA map released by the data providers; the inverse of that alignment brings the tumour labels into the diffusion scan. In both cohorts the two images are stored with the front-to-back axis in opposite order, so that the correct alignment lay at the limit of the ±90° search range of `flirt`. In many patients the search stopped at an alignment with the head turned back to front, which puts the labels on the wrong side of the brain.

**Detection and extent.** In the rotation test of a UPENN-GBM pilot patient, two of the three rotated copies were assigned the opposite tumour side. The alignment was then checked in every patient processed so far, by the correlation between the patient's aligned FA map and the released one and by comparing the tumour side with that read directly from the providers' segmentation.

| | Patients checked | Correlation 0.26 or lower | of these, tumour side reversed | Correlation 0.72 or higher | In between |
|---|---|---|---|---|---|
| UCSF-PDGM | 320 | 256 | 255 | 63 | 1 (0.51) |
| UPENN-GBM | 45 | 23 | 23 | 22 | 0 |

The second image implementation had not detected the error because it receives the labels already in the diffusion scan.

**Withdrawn.** Every result that depended on the labels in the diffusion scan: tumour side, contralateral hemisphere, lesion voxels left out of the spheres, lesion mask of the registration, lateralisation, contralateral core and validity counts.

**Correction.** Both images are first rewritten in the standard storage order (`fslreorient2std`, no interpolation); the same `flirt` call is run on these copies, and the three matrices are joined into the matrix between the original images.

**Redone.** Every patient of both cohorts was processed again from step 3; both pilots, the decision on cohort inclusion, the rotation tests and the comparison with the second implementation were repeated.

Effect on numbers: all exposure-side numbers changed; none had been frozen and no outcome was involved.

Results on the corrected data:

1. **Alignment, pilot patients.** Correlation 0.52 to 0.90 in UCSF-PDGM (20 patients) and 0.85 to 0.94 in UPENN-GBM (17 patients). The tumour side agreed with the providers' segmentation in all 37.
2. **UCSF-PDGM pilot.** All 20 patients were processed and had a lateralised tumour, no contralateral core and a valid contralateral index.
3. **UPENN-GBM pilot and cohort inclusion.** Of 20 patients, 3 did not have the expected diffusion scheme and 17 were processed; 4 had a contralateral core, 2 of whom were also not lateralised. All of the remaining 13 had a valid contralateral index (the rule asks for at least 70%, with at least 10 patients). UPENN-GBM therefore entered the study.
4. **Registration to the template.** Settings unchanged. Correlation with the template in the contralateral hemisphere: median 0.76 in UCSF-PDGM and 0.75 in UPENN-GBM.
5. **Rotation test.** The reoriented primary index changed by −0.4%, −0.3% and +0.4% in UCSF-PDGM and by −0.8%, +0.1% and +1.1% in UPENN-GBM (criterion: less than 2%). Without reorientation the changes were −14.0%, −1.1% and −2.4%, and −16.3%, −1.6% and +1.1%. The tumour side was the same in every copy.
6. **Second image implementation, pilot patients.** Intraclass correlation 1.0000 in both cohorts; validity, tumour side, lateralisation, contralateral core and volumes identical.

Rules added with the correction:

7. **Limit of the alignment correlation.** A patient whose correlation is below 0.35 is not counted as processed. The limit was first set at 0.50 and was lowered before any corrected result beyond the two pilots had been read, because a correctly aligned but noisy scan had a correlation of 0.52. Known errors imposed on correct alignments in three patients gave 0.02 to 0.15 (half turn), 0.19 to 0.29 (left–right mirror), 0.25 to 0.34 (tilt of 20°), 0.30 to 0.40 (turn of 10°) and 0.35 to 0.42 (shift of 5 mm); errors of a few millimetres or degrees are therefore not detected. About 190 patients had been processed again at that time and none was below 0.50, so the change altered no result.
8. **Tumour side.** The side found by the pipeline must equal the side read from the providers' segmentation whenever at least 80% of the lesion lies on one side there; otherwise the patient is not counted as processed.
9. **Storage order.** A diffusion scan not stored in the axis order of the template is not processed, and is counted. Every scan was in the order of the template.
10. **Earlier results.** Results computed before the correction cannot enter the exposure tables.
11. **Quality-control picture.** A second row shows the released FA map and the patient's aligned FA map with the same tumour outline. The pictures of patients with a correlation between 0.35 and 0.65 are inspected. The picture never changes the exposure table.

## Amendment 6. Agreement between the specification and the code (16 November 2026)

Items 1, 5, 6 and 7 change code; the others record what was done or fix a wording.

1. **Lateralisation.** Section 4 asks for at least 80% of lesion voxels on one side. The main pipeline had left the voxels of the midline column out of the denominator; it now divides by all lesion voxels, as specified. The choice was made on the wording, before the patients it moves were counted: of 284 patients measured both ways, 2 changed from lateralised to not lateralised, one in each cohort; the largest change of the lateral fraction was 0.06. Tumour side and contralateral core did not change.
2. **Pilot sample.** In UCSF-PDGM it was drawn from the 326 clinically eligible patients; in UPENN-GBM from the 414 clinically eligible patients with a pre-operative diffusion series in the archive, not from all 475. Effect on the exposure tables: none.
3. **UPENN-GBM series.** The examination taken is the earliest that holds a diffusion series. A patient with more than one diffusion series in that examination is set aside. Effect: none, because each of the 414 patients has one series.
4. **UCSF-PDGM scheme.** It is checked on the number of volumes only, because the providers release one table of b-values for the whole cohort. A scan whose gradient table and b-values differ in length is set aside at processing. Effect: no such scan.
5. **Rounding in the permutation counts.** A permuted statistic that differs from the observed one only by rounding counts as equal: for question 2, within 10⁻⁹ × max(1, |T|); for question 4, within a relative difference of 10⁻⁹ of the smallest P value (in the second implementation, within 10⁻⁹ × max(1, statistic) of the likelihood-ratio statistic). The second implementation already did this; the first compared exactly and was changed. Effect: none unless a permutation leaves every exposure unchanged. Result added to the amendment later, before the exposure tables were frozen: after this change the two survival implementations gave the same 90 result rows on a simulated data set of 765 patients.
6. **Patients not processed** are counted by reason. This had been stated in amendment 5, item 9, but not implemented.
7. **The list of patients** with an alignment correlation between 0.35 and 0.65 is written by the code.
8. **Wording.** (a) In question 2, the exposure variants that are permuted are the eight variants of the ALPS index; the control index is not permuted. (b) In the checks on simulated outcomes, the S0 exposure is standardised. (c) The `fnirt` settings are those of the non-linear option of the published `alps` script (commit e6f58e7), whose default is linear registration only. (d) When the header of a UPENN-GBM scan gives no readout time, 0.05 s is used; with one phase-encoding direction and no field map this does not change the corrected images.

## Amendment 7. Second image implementation at the edge of the scanned volume (17 November 2026)

The main pipeline and the exposure tables are not affected. In one UPENN-GBM scan the scanned volume ends inside a control sphere on the tumour side, and the second implementation stopped there, because the Jacobian of the registration is not defined beyond the scanned volume. The main pipeline had already marked this sphere as not valid (37 of 81 voxels retained).

1. A template voxel whose position lies beyond the scanned volume has no Jacobian. For a voxel inside it, the differences use only positions inside the volume. A Jacobian whose determinant is not positive is treated as undefined.
2. If a retained voxel of a sphere has no Jacobian, the second implementation gives no reoriented tensor for that sphere and marks it not valid.
3. The comparison of the two implementations fails if any sphere has a retained voxel without a Jacobian, or if any output was written by an earlier version of the second implementation.
4. Both cohorts were measured again with this version.

Results of the comparison, before the exposure tables were frozen:

- **UCSF-PDGM, 326 patients.** Intraclass correlation of the primary index 1.0000; validity identical in all 3,912 spheres; tumour side, lateralisation, contralateral core and volumes identical.
- **UPENN-GBM, 369 patients.** Intraclass correlation 0.9997; validity identical in all 4,428 spheres; tumour side, lateralisation, contralateral core and volumes identical.
- **Largest difference.** In UPENN-GBM the primary index differed by more than 0.01% in 14 of 359 patients and by 4.3% in one. The difference arises in voxels whose least-squares tensor has a negative eigenvalue, which `dtifit` keeps as fitted and DIPY raises to just above zero. Neither implementation was changed.
- **Known defect of the second implementation, not corrected.** Its count of retained voxels next to a fit with a negative eigenvalue stays at zero in UPENN-GBM, because it tests the smallest eigenvalue against 10⁻⁹ and DIPY sets it to 1.001 × 10⁻⁹. The comparison does not use this count.

## After the outcomes were unsealed

No registered rule, exposure table, model or interpretation was changed. What was added or changed after that point:

- The presentation of tables, figures and text. In Supplementary Figure S2 the vertical range was extended, because a text box covered part of the upper confidence limits.
- A note on the estimate of Nath et al., whose paper does not state its scale. Read per SD of our index, our estimate would be 0.90 (0.72–1.13) against the published 0.92, a distance of 0.02 on the log scale. The pre-specified count of published analyses within the tolerance (2 of 7) is unchanged.
- The report of the checks (Supplementary Table S4).
- The exploratory analysis below.

## Exploratory analysis of non-linearity (not registered)

This analysis was decided on 17 November 2026, after the results of the registered analyses were known. The idea came from those results: in UCSF-PDGM the splits of the index favoured a higher index while the estimate per SD did not. Its specification was time-stamped on 17 November 2026 at 13:12 UTC, before any code of this analysis was run on the outcomes.

**Patients, exposure and covariates.** Each cohort separately, with the patients, the standardised exposure z and the covariates of the primary model S0. Cox model, Efron's method for ties.

**Spline.** Restricted cubic spline of z with three knots t1 < t2 < t3 at the 10th, 50th and 90th percentiles (R type 7). Two terms: x1 = z and

x2 = [(z − t1)³₊ − (z − t2)³₊ (t3 − t1)/(t3 − t2) + (z − t3)³₊ (t2 − t1)/(t3 − t2)] / (t3 − t1)²,

where (u)₊ is u if positive and 0 otherwise.

**Test.** Likelihood-ratio test with 1 degree of freedom of the model with x1, x2 and the covariates against the model with x1 and the covariates. P values are not adjusted for multiplicity. Wording fixed in advance: "the test indicated a non-linear relation" if P < 0.05, otherwise "the test did not indicate a non-linear relation".

**Description.** Hazard ratios at the 10th and 90th percentiles of the index relative to the median, with Wald 95% confidence intervals, reported whatever the test gives.

**Check on simulated outcomes.** With a linear relation the test had to reject in 2% to 9% of 200 data sets in each cohort; otherwise the analysis would not have been run. It rejected in 5.0% (UCSF-PDGM) and 6.5% (UPENN-GBM) at a hazard ratio of 1.00, and in 6.5% and 7.0% at a hazard ratio of 0.80 per SD. With a threshold relation (hazard ratio 0.65 above the 67th percentile) it rejected in 17.0% and 4.0% of data sets, so it has little power against a relation of that kind.

**Result.** UCSF-PDGM (293 patients, 173 deaths): likelihood-ratio statistic 4.63, P = 0.031, the test indicated a non-linear relation; hazard ratio against the median index 0.81 (0.57–1.16) at the 10th percentile and 0.66 (0.45–0.97) at the 90th. UPENN-GBM (306 patients, 295 deaths): statistic 0.12, P = 0.734, the test did not indicate a non-linear relation; hazard ratios 0.93 (0.72–1.20) and 1.03 (0.86–1.25). The two implementations agree to four significant figures. The analysis was suggested by the data and the test was positive in one cohort of two; it changes no registered interpretation, and no further analysis was built on it.

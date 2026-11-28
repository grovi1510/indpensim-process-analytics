# M3 decisions record: Raman PLS model for penicillin

Recorded before fitting, same rule as M2. Data: IndPenSim (simulated). Change a decision only with a dated note saying why.

## Fixed (Nov 22)

1. **Reference value (y):** offline penicillin (`P_offline`), the analogue of a lab assay, matched to the Raman spectrum in the same row. The simulated online penicillin (`P_online`) is kept only as a comparison: in a real plant the true value is unknown.
   - Observation: after 30 h, offline minus online averages −0.09 g/L (5th–95th percentile −0.18 to +0.10, n = 1,762). Not investigated; reported as reference-method error.
2. **Samples:** offline sample times from 2.2 h, when Raman starts (the 1 h sample has an all-zero spectrum; 100 rows dropped). 1,962 spectra: 1,039 train (53 batches), 527 test (27), 198 test_disturbance (10), 198 test_fault (10). Early near-zero samples (about 0.001 g/L) are kept.
3. **Data roles (from `splits/batch_split.csv`):** calibration and cross-validation on `train` only. `test` is touched once, in M3.3. `test_disturbance` (90 h event) and `test_fault` are reported separately and never used for calibration.
4. **Preprocessing:** ~~SNV, then~~ Savitzky–Golay first derivative (2nd-order polynomial, 15-point window). Mean-centred inside PLS, no variance scaling. Not tuned on test data.
   - **Changed Nov 22 (before the test set was opened).** The pre-registered SNV + SG model gave RMSECV 4.5 g/L, worse than predicting penicillin from batch time alone, with a time-shaped residual pattern and noise-like coefficients. Leave-batch-out CV on training batches only (`R/14a_preprocessing_cv.R`, `results/m3_preprocessing_cv.csv`):

     | Preprocessing | LVs (one-SE) | RMSECV (g/L) | R²CV |
     |---|---|---|---|
     | Raw | 22 (minimum at the 25 cap) | 0.197 | 0.9996 |
     | SNV | 15 | 2.958 | 0.918 |
     | **SG 1st derivative** | **2** | **0.259** | **0.9994** |
     | SNV + SG (pre-registered) | 18 | 4.171 | 0.838 |
     | Time only (no Raman) | – | 3.709 | 0.872 |

   - Reading: SNV divides out overall intensity, and in this simulation the intensity carries concentration information, so SNV removes signal. SG derivative alone is chosen over raw: almost the same error with 2 LVs instead of 22, and raw's minimum sits at the search cap. This choice was made after seeing the CV table (training data only); the reasoning is parsimony, and raw is reported as the alternative.
   - An RMSECV of 0.26 g/L is close to the offline reference's own disagreement with the simulated true value (5th–95th percentile −0.18 to +0.10 g/L, see #1), so much lower is not expected.
5. **Number of latent variables:** leave-batch-out cross-validation on the training batches (one batch per fold). Choose the smallest number of LVs whose cross-validated MSE is within one standard error (between batches) of the minimum. Search up to 15.
6. **Spectral range:** 300–2393 cm⁻¹ (2393 is the upper end left after the derivative window). Below 300 cm⁻¹ the preprocessed spectrum is a rising baseline that changes with batch age, not bands. Sensitivity check: the same cross-validation on 300–1800 cm⁻¹ (without the band near 2000 cm⁻¹), reported alongside; it does not replace the main range.
7. **M2 Phase I batches:** kept in calibration. Being unusual for process monitoring is not a reason to drop a batch from a spectral calibration. Training samples beyond the 99% PLS T² or Q limits are reviewed and reported, not removed automatically; a batch is removed only with a documented cause, and then the model is reported with and without it.
   - **Review, Nov 22 (2-LV SG model):** Q 12 of 1,039 beyond 99% (about 10 expected). T² 36, concentrated in batches 9, 30, 33, 34, 40, 49 and 51, all at 168 h or later. These samples are high-leverage (extreme scores), not misfits: CV RMSE 0.268 g/L for those batches vs 0.258 for the rest, largest absolute error 0.89 vs 0.98 g/L. No cause for removal found; all kept.

## Known limitation to test in M3.3

8. **Time confound.** In the training batches, offline penicillin correlates with batch time (r = 0.91), and the wavenumber-by-wavenumber correlation of the SNV + SG spectrum with penicillin is almost identical to its correlation with time (r = 0.99 between the two profiles). The model may partly read batch age. The SG-only model beats a time-only model by a factor of about 14 in CV (0.26 vs 3.71 g/L), so it is not only reading batch age; M3.3 still checks prediction errors against batch time and on batches where penicillin departs from its usual time course (low-titer and fault batches).

## Acceptance criteria (fixed Nov 27, before the test set was opened)

9. **Pass/fail on the 27 `test` batches** (offline penicillin as reference, 2-LV SG model, predicted once):
   - RMSEP ≤ 0.5 g/L (about twice the CV error of 0.26 g/L; about 1.4% of the 0–36 g/L range).
   - |bias| ≤ 0.1 g/L (the size of the offline reference's own offset, #1).
   - Slope of predicted on offline between 0.97 and 1.03 (full test set).
   - Stability: each control strategy (recipe, operator, Raman APC) meets the RMSEP and bias limits on its own.
   - **Reported, not pass/fail:** 90 h event batches (`test_disturbance`) and fault batches (`test_fault`); errors by batch time and against a time-only benchmark (#8); share of test samples beyond the training 99th percentiles of T² and Q (empirical limits replace the F-based T² limit, which flagged 36 training samples against about 10 expected).
   - If a criterion fails, the model is not refitted on test results; the failure is reported with its likely cause.

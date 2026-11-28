# M3: Validation report for a Raman PLS model of penicillin concentration
Gabriela Rovi
2026-11-27

> **All data in this report is simulated.** It comes from the IndPenSim
> benchmark, not from a real plant. This is a portfolio document written
> in the style of a model validation report; it is not a controlled GxP
> record.

|  |  |
|----|----|
| Document | M3 validation report, Raman PLS model for penicillin, version 1.0 |
| Model | PLS regression, 2 latent variables, Savitzky-Golay first derivative, 300-2393 cm$^{-1}$ |
| Data | IndPenSim v2 (simulated), DOI 10.17632/pdnjz7zz5x.2, CC BY 4.0 |
| Decisions record | `docs/m3_decisions.md` |
| Code | `R/13_raman_load.R`, `R/14_pls_calibration.R`, `R/14a_preprocessing_cv.R`, `R/15_pls_test.R` |

# Summary

**In plain language.** The purpose of this work was to determine whether
penicillin concentration could be read directly from the Raman spectra
recorded in the fermenter. A spectrum is recorded every 12 minutes,
while the offline assay is only available every 12 hours, so a reliable
model would allow the process to be followed between lab results. The
model was built on 53 batches and then tested once on 27 batches it had
never seen, against pass criteria that were written down before the
test. It passed every criterion, with a typical error of about 0.26 g/L
over a range of 0 to 36 g/L. This is close to the disagreement between
the offline values and the simulator’s true concentration, so the model
performs about as well as the reference allows. Additionally, it
remained accurate through the 90 h process disturbance and on the fault
batches, and it flagged the batches that moved outside the conditions it
was built on.

- **Acceptance (27 test batches, 527 samples):** RMSEP 0.256 g/L (limit
  0.5), bias -0.001 g/L (limit $\pm$ 0.1), slope 1.002 (limit
  0.97-1.03). Each control strategy passes on its own. **Verdict:
  PASS.**
- **Calibration:** leave-batch-out RMSECV 0.259 g/L with 2 latent
  variables; the test error matches it.
- **Not just batch age:** on the fault batches, predicting penicillin
  from batch time alone gives an error of 9.62 g/L; the PLS model gives
  0.25 g/L.
- **90 h event:** error during the event window equals the error before
  and after it (Section 7.2).
- **One deviation from plan:** the pre-registered preprocessing (SNV +
  derivative) failed in cross-validation and was replaced before the
  test set was opened (Section 6). This was the most informative finding
  of the milestone.

**Conclusion:** the model met all pre-defined acceptance criteria and
was determined to be fit for its intended use (Section 2), within the
limitations in Section 9.

# Purpose and scope

The purpose of this report was to document the development and
validation of a partial least squares (PLS) model that predicts
penicillin concentration from in-line Raman spectra, and to establish
whether it is fit for its intended use.

**Intended use.** Estimate penicillin concentration (g/L) in the
fermenter from in-line Raman spectra between offline assays, for process
monitoring.

**Scope.** All three control strategies in the benchmark (recipe-driven,
operator-controlled, Raman-based advanced process control), from 2.2 h
(first spectrum) to end of batch, over the calibrated range of about 0
to 36 g/L.

**Out of scope.** Use in closed-loop control; release decisions; real
plants or other products; instrument-to-instrument transfer.

# Data

- **Source:** IndPenSim, Goldrick et al., Mendeley Data, DOI
  10.17632/pdnjz7zz5x.2, CC BY 4.0. Simulated data. Subset and
  transformed here.
- **Spectra:** 2,200 Raman intensities per sample, 201-2400 cm$^{-1}$,
  recorded every 0.2 h from 2.2 h.
- **Reference values:** offline penicillin concentration, sampled about
  every 12 h, used as the analogue of a lab assay. Each offline value is
  matched to the spectrum from the same time point. After 30 h, offline
  values read on average 0.09 g/L below the simulator’s true
  concentration (5th-95th percentile -0.18 to +0.10 g/L, n = 1,762).
  This is treated as reference-method error.
- **Samples:** 1,962 matched spectra. The 1 h offline sample is dropped
  because Raman starts at 2.2 h.
- **Split:** fixed before any modelling (`splits/batch_split.csv`, seed
  20261031, shared with M1, M2 and the digital twin project).

| Role | Batches | Spectra | Use |
|----|----|----|----|
| train | 53 | 1,039 | Calibration and cross-validation |
| test | 27 | 527 | Acceptance test, used once |
| test_disturbance | 10 (90 h event) | 198 | Robustness, reported only |
| test_fault | 10 (faults 91-100) | 198 | Robustness, reported only |

# Model development

## Preprocessing and spectral range

The spectra were preprocessed with a Savitzky-Golay first derivative
(2nd-order polynomial, 15-point window) and then mean-centred inside
PLS, without variance scaling. The spectral range was set to 300-2393
cm$^{-1}$ for two reasons:

1.  Below 300 cm$^{-1}$ the spectrum is a rising baseline that changes
    with batch age, rather than chemical bands.
2.  2393 cm$^{-1}$ is the upper end left after the derivative window
    removes 7 points at each edge.

<img src="../figures/raman_preprocessing.png" style="width:95.0%"
alt="Raman spectra of one training batch at its offline samples. SNV (middle) was pre-registered but removes concentration information here and is not used (Section 6)." />

## Number of latent variables

The number of latent variables was chosen by leave-batch-out
cross-validation on the 53 training batches, with one batch held out per
fold. The smallest number whose cross-validated MSE was within one
between-batch standard error of the minimum was selected. For the main
range, 2 latent variables were selected (RMSECV 0.259 g/L).
Additionally, the 300-1800 cm$^{-1}$ range was run as a sensitivity
check and also selected 2 (RMSECV 0.262 g/L). Therefore, the result does
not depend on the band near 2000 cm$^{-1}$ or on the exact cut-off.

<img src="../figures/pls_rmsecv.png" style="width:85.0%"
alt="Leave-batch-out RMSECV by number of latent variables for the main range and the sensitivity range." />

## Calibration performance

| Range                  | Wavenumbers | LVs | RMSECV (g/L) | Bias (g/L) | $R^2$ (CV) |
|:-----------------------|------------:|----:|:-------------|:-----------|:-----------|
| 300-2393 (main)        |        2094 |   2 | 0.259        | 0.000      | 0.999      |
| 300-1800 (sensitivity) |        1501 |   2 | 0.262        | 0.000      | 0.999      |

Leave-batch-out cross-validation, 53 training batches.

<img src="../figures/pls_cv_pred_vs_obs.png" style="width:60.0%"
alt="Cross-validated predictions against offline penicillin, training batches." />

## Calibration sample review

Training samples beyond the 99% limits of Hotelling’s $T^2$ or Q were
reviewed rather than removed automatically. Q flagged 12 of 1,039
samples, close to the 10 expected by chance. On the other hand, $T^2$
flagged 36, concentrated in batches 9, 30, 33, 34, 40, 49 and 51, all at
168 h or later. These samples were determined to be high-leverage
(extreme scores) but well described by the model, as their
cross-validated error was 0.268 g/L against 0.258 g/L for the remaining
batches. No cause for removal was found, and all batches were kept. The
batches removed from the M2 monitoring reference were also kept here,
since being unusual for process monitoring is not a reason to remove a
batch from a spectral calibration.

# Acceptance criteria

The acceptance criteria were fixed on Nov 27, 2026 and committed to the
repository (commit `df8373f`) before the test script was run. They were
applied to the 27 `test` batches, which were predicted once.

| Criterion | Limit | Basis |
|----|----|----|
| RMSEP | $\le$ 0.5 g/L | About twice the CV error; about 1.4% of the range |
| Bias | within $\pm$ 0.1 g/L | Size of the offline reference’s own offset |
| Slope, predicted on offline | 0.97 to 1.03 | Full test set |
| Stability | Each control strategy meets the RMSEP and bias limits | Recipe, operator, Raman APC |

The event and fault batches, the errors by batch time and against a
time-only benchmark, and the share of test samples beyond the training
99th percentiles of $T^2$ and Q were reported but not assigned a
pass/fail outcome. It was also decided in advance that a failed
criterion would be reported with its likely cause, and that the model
would not be refitted on test results.

# Deviations from plan

**D1. Preprocessing.** The plan was SNV followed by a Savitzky-Golay
first derivative; the SG first derivative alone was used. On Nov 22,
using training cross-validation only, the planned model gave an RMSECV
of 4.5 g/L, worse than predicting penicillin from batch time alone (3.71
g/L), with time-shaped residuals and noise-like coefficients. The
preprocessing options in Table 2 were then compared on the training
batches. The preprocessing was therefore chosen after seeing
cross-validation results, but on training data only, and the test set
was still closed.

**D2. $T^2$ limit.** The plan was a $T^2$ limit from the F distribution;
the empirical 99th percentile of the training samples was used instead.
The F limit flagged 36 training samples against about 10 expected. The
change was recorded on Nov 27 together with the acceptance criteria,
before testing, and it affects only the reported (not pass/fail)
applicability check.

| Preprocessing                     | LVs | RMSECV (g/L) | $R^2$ (CV) |
|:----------------------------------|:----|:-------------|:-----------|
| Raw spectra                       | 22  | 0.197        | 1.000      |
| SNV                               | 15  | 2.958        | 0.918      |
| SG 1st derivative (chosen)        | 2   | 0.259        | 0.999      |
| SNV + SG 1st derivative (planned) | 18  | 4.171        | 0.838      |
| Batch time only (no Raman)        | \-  | 3.709        | 0.872      |

D1 evidence: leave-batch-out CV on training batches, 300-2393 cm-1.

SNV divides each spectrum by its own overall intensity. In this
simulation, the overall intensity carries concentration information, so
SNV removed part of the signal the model needed. The SG derivative was
selected over the raw spectra for two reasons:

1.  It reached almost the same error with 2 latent variables instead of
    22, and a simpler model is more likely to hold on new batches.
2.  The minimum for the raw spectra sat at the search limit of 25 latent
    variables, so its optimum could not be confirmed.

# Results

## Acceptance test

| Set                 |   n | RMSEP (g/L) | Bias (g/L) | Slope | $R^2$ | Verdict |
|:--------------------|----:|:------------|:-----------|:------|:------|:--------|
| All test batches    | 527 | 0.256       | -0.001     | 1.002 | 0.999 | PASS    |
| Recipe-driven       | 178 | 0.265       | -0.020     | \-    | 0.999 | PASS    |
| Operator-controlled | 176 | 0.265       | 0.008      | \-    | 0.999 | PASS    |
| Raman APC           | 173 | 0.235       | 0.010      | \-    | 1.000 | PASS    |

Acceptance test, 27 test batches, predicted once.

All criteria were met. The test error (0.256 g/L) matched the
cross-validation error (0.259 g/L), which indicates that the
cross-validation gave a realistic estimate of performance on new
batches. The worst test batch was batch 21 (RMSEP 0.324 g/L, largest
single error 0.79 g/L).

<img src="../figures/pls_test_pred_vs_obs.png" style="width:100.0%"
alt="Predictions on held-out batches against offline penicillin." />

## Robustness: 90 h event and fault batches

| Group              |   n | RMSEP (g/L) | Bias (g/L) | Slope | $R^2$ |
|:-------------------|----:|:------------|:-----------|:------|:------|
| Test (27)          | 527 | 0.256       | -0.001     | 1.002 | 0.999 |
| 90 h event (10)    | 198 | 0.257       | -0.036     | 1.000 | 0.999 |
| Faults 91-100 (10) | 198 | 0.246       | -0.036     | 1.001 | 0.999 |

All held-out groups at the offline samples. Event and fault results are
reported, not pass/fail.

The offline samples are 12 h apart and miss the event itself. Therefore,
the event batches were also predicted every 0.2 h from 76 to 104 h and
compared with the simulator’s true penicillin concentration. The error
during the event window was the same as the error before and after it.
The bias of about -0.08 g/L against the true value is the expected
offset of the offline reference the model was calibrated on (Section 3).
The most interesting observation was that penicillin production stalls
around the event in several batches, and the predictions followed the
stall.

| Window | n | RMSE vs true (g/L) | Bias vs true (g/L) | % beyond $T^2$ | % beyond Q |
|:---|---:|:---|:---|---:|---:|
| before (76-86 h) | 550 | 0.262 | -0.083 | 0 | 0.7 |
| event (86-92 h) | 330 | 0.241 | -0.062 | 0 | 0.6 |
| after (92-104 h) | 671 | 0.261 | -0.082 | 0 | 0.9 |

Event batches, every 0.2 h from 76 to 104 h. Reference: the simulator’s
true penicillin, which a real plant would not have.

<img src="../figures/pls_event_window.png" style="width:100.0%"
alt="Predictions through the 90 h event, every 0.2 h. Dashed: the aeration step at 90.2 h." />

## Does the model read penicillin or batch age?

In the training batches, penicillin correlates with batch time (r =
0.91), so a spectral model could appear accurate while only tracking
batch age. Two checks were performed to address this:

- **Against a time-only benchmark** (natural spline of penicillin on
  time, fitted on training batches), the PLS error is lower by a factor
  of about 17 on test batches (0.26 vs 4.30 g/L) and about 39 on fault
  batches (0.25 vs 9.62 g/L), where faults change the penicillin
  trajectory.
- **Errors by batch time** showed a small pattern: about -0.1 g/L in the
  first 48 h, about +0.07 g/L from 48 to 144 h, and slightly negative
  late in the batch. It stayed well inside the acceptance limits but is
  reported as a residual structure.

| Time (h)   |   n | Mean error (g/L) | RMSE (g/L) |
|:-----------|----:|:-----------------|:-----------|
| \[0,24\]   |  54 | -0.109           | 0.244      |
| (24,48\]   |  54 | -0.071           | 0.260      |
| (48,72\]   |  54 | 0.069            | 0.277      |
| (72,96\]   |  54 | 0.053            | 0.233      |
| (96,120\]  |  54 | 0.084            | 0.247      |
| (120,144\] |  54 | 0.076            | 0.231      |
| (144,168\] |  54 | -0.023           | 0.262      |
| (168,192\] |  54 | -0.011           | 0.241      |
| (192,216\] |  47 | 0.014            | 0.284      |
| (216,240\] |  39 | -0.080           | 0.277      |
| (240,264\] |   7 | -0.234           | 0.300      |
| (264,288\] |   2 | -0.047           | 0.053      |

Test batches: prediction error by 24 h window.

<img src="../figures/pls_test_residuals_time.png" style="width:95.0%"
alt="Prediction errors against batch time, held-out batches. Dotted lines at +/- 0.5 g/L for scale (the RMSEP limit applies to the whole set, not single samples)." />

## Applicability domain ($T^2$ and Q)

| Group              |   n | % beyond $T^2$ | % beyond Q |
|:-------------------|----:|---------------:|-----------:|
| Test (27)          | 527 |            1.5 |        1.1 |
| 90 h event (10)    | 198 |            0.0 |        1.0 |
| Faults 91-100 (10) | 198 |           13.6 |        0.0 |

Share of samples beyond the training 99th percentiles (about 1% expected
for batches like the training set).

| Batch | Fault onset (h) | Samples beyond $T^2$ | First (h) | Last (h) | Final penicillin (g/L) |
|---:|---:|---:|---:|---:|---:|
| 91 | 20 | 8 | 180 | 258 | 3.2 |
| 94 | 20 | 4 | 204 | 230 | 6.2 |
| 95 | 20 | 4 | 180 | 211 | 6.1 |
| 99 | 20 | 6 | 192 | 251 | 5.5 |
| 100 | 20 | 5 | 192 | 230 | 5.7 |

Fault batches beyond the $T^2$ limit. Fault onset from
results/fault_detection.csv (M2).

The test and event batches sat inside the calibration space at about the
expected rate. On the other hand, the fault batches exceeded the $T^2$
limit in 13.6% of samples, all from 180 h onward and all in faults that
began at 20 h. Therefore, $T^2$ was not detecting the faults themselves
(the M2 PCA model does that, at onset). Instead, it showed that these
batches reach late-batch compositions the calibration never saw, mostly
at low titer. The predictions on them remained accurate; however, in use
these samples should be treated as extrapolation and confirmed with an
offline assay.

# Conclusion

The purpose of this milestone was to determine whether a Raman PLS model
could predict penicillin concentration on batches it had never seen, to
a standard set in advance. The 2-LV model met every pre-defined
acceptance criterion on 27 test batches, with an error close to the
uncertainty of the reference method and consistent across the three
control strategies. Additionally, it was robust to the 90 h event and to
the faults in the benchmark, it was shown to measure penicillin rather
than batch age, and its $T^2$ statistic flagged compositions outside the
calibration space. In the end, the model was determined to be fit for
its intended use, within the limitations below.

## Future Work

- **Real or harder spectra.** The method should be repeated on data with
  fluorescence drift, probe fouling and noise, as real Raman data would
  include. The preprocessing comparison (D1) would need to be repeated,
  since the best choice depends on how the spectra are generated.
- **Model lifecycle.** A maintenance plan should be defined: periodic
  checks against offline assays, a trigger for recalibration based on
  $T^2$ and Q, and a procedure for instrument changes.
- **Uncertainty of the test error.** A confidence interval for the
  RMSEP, by resampling batches, would quantify the margin to the 0.5 g/L
  limit. It was not computed here because the margin is wide (0.256
  against 0.5 g/L).
- **Digital twin comparison.** The next project will compare a
  mechanistic and data-driven twin against these results, using the same
  train/test split.

# Limitations

- **Simulated data.** IndPenSim generates the spectra from the simulated
  broth composition. Real Raman data add fluorescence drift, probe
  fouling, laser power changes and instrument-to-instrument differences,
  so real-plant errors would be larger. The results show the method, not
  plant performance.
- **Reference values are simulated offline assays,** about 20 per batch.
  The model cannot be more accurate than this reference, and its bias
  against the true value is the reference’s own offset.
- **Preprocessing was changed after seeing cross-validation results**
  (D1). Training data only, documented before testing, but it is still a
  data-driven choice.
- **One test.** The test set was used once. There is no independent
  second test set, and no assessment over time (instrument drift, model
  maintenance).
- **Small time-structured residuals** of about $\pm$ 0.1 g/L remain.
- **Applicability domain.** Late, low-titer fault batches lie outside
  the calibration space ($T^2$). Accuracy there is observed, not
  guaranteed.

# Traceability

- **Load and preprocess spectra:** `R/13_raman_load.R`. Figures
  `raman_preprocessing.png`, `raman_corr_penicillin.png`.
- **Calibration, LV selection, sample review:**
  `R/14_pls_calibration.R`. Results `m3_cv_rmsecv.csv`,
  `m3_lv_selected.csv`, `m3_calibration_outliers.csv`.
- **Preprocessing comparison (D1):** `R/14a_preprocessing_cv.R`. Results
  `m3_preprocessing_cv.csv`.
- **Acceptance test and robustness:** `R/15_pls_test.R`. Results
  `m3_test_*.csv`, `m3_event_window.csv`, `m3_fault_T2.csv`,
  `m3_T2_Q_limits.csv`.

Package versions are recorded in `renv.lock`. Every modelling decision,
with its date, is in `docs/m3_decisions.md`. Raw data are not in the
repository; see the README to download them.

# References

- Goldrick S., Ştefan A., Lovett D., Montague G., Lennox B. (2015). The
  development of an industrial-scale fed-batch fermentation simulation.
  *Journal of Biotechnology*, 193:70-82.
- Goldrick S., Duran-Villalobos C.A., Jankauskas K., Lovett D., Farid
  S.S., Lennox B. (2019). Modern day monitoring and control challenges
  outlined on an industrial-scale benchmark fermentation process.
  *Computers & Chemical Engineering*.
  doi:10.1016/j.compchemeng.2019.05.037
- IndPenSim dataset v2, Mendeley Data, DOI 10.17632/pdnjz7zz5x.2,
  licensed CC BY 4.0.

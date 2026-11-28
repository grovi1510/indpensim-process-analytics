# M2: PCA monitoring of the 90 h event
Gabriela Rovi
2026-11-27

> **All data in this report is simulated.** It comes from the IndPenSim
> benchmark, not from a real plant.

## In plain language

The penicillin fermentation process is watched through a dozen sensors
at once: oxygen, CO₂, pH, temperature and pump flows. In Milestone 1,
each sensor was watched on its own chart. That approach flagged the
batches with the 90 h disturbance as “unusual” long before anything
happened, which is of little use to an operator.

The purpose of this milestone was to combine the sensors into one model
of normal operation (principal component analysis, PCA) that raises an
alarm when a batch moves away from it. The combined model raised the
alarm when the disturbance actually happened, within about 2.5 hours of
it, in 7 of the 10 affected batches, against 1 of 10 for the
single-sensor charts. However, it did not reduce false alarms, as about
a third of normal batches still alarmed at some point. Additionally, it
was slower than a simple pH chart for faults that move only pH. In the
end, the practical answer is to use both: the combined model for
disturbances that move many signals together, and single charts on the
critical controlled variables.

## Summary

- **Reference:** 45 normal training batches from all three control
  strategies, after a pre-registered Phase I review removed 6 batches
  (9, 30, 39, 61, 67, 73).
- **Model:** observation-wise PCA on 13 online variables, each
  standardized against the reference trajectory. One component was
  retained (broken-stick rule), so T² tracks metabolic activity and Q
  tracks everything else.
- **Alarm rule:** 3 consecutive samples (0.6 h) beyond the limit on T²
  or Q. The pre-registered per-sample 99% limits alarmed on 19/27 normal
  test batches, so the limits were recalibrated at the batch level, on
  the reference batches only.
- **The 90 h event:** the first alarm fell within 2 h before to 4 h
  after onset in 7/10 event batches, against 1/10 for the M1 charts. Two
  were missed: batch 89 (a mild event) and batch 44 (oscillating spikes
  that never lasted three samples).
- **False alarms:** 9/27 normal test batches, against 10/27 in M1, so no
  improvement was achieved.
- **Faults 91–100:** 6/10 were detected at onset, against 8/10 in M1.
  The two pH faults (92, 98) were detected about 60 h late, because a
  shift in one variable is diluted across thirteen.

## Purpose

M1 showed that univariate charts flag the 90 h event batches early but
not at the event itself. The purpose of this milestone was to determine
whether a multivariate model could detect the event when it happens, and
at what cost in false alarms and fault detection. The M1 results were
used as the bar to beat.

All choices (reference set, Phase I rule, number of components, limits
and alarm rule) were written down before the step they govern, in
[`docs/m2_decisions.md`](../docs/m2_decisions.md). Two things were set
after seeing results: the alarm limits, which were revised after the
first monitoring run, and the −2 h allowance in the event summary. Both
are reported alongside the pre-registered version.

## Method

### Reference set and Phase I

- **Start:** all 53 training batches except 7 and 20 (excluded in M1)
  were used, giving 51 batches across the three control strategies. The
  plant runs all three strategies, so the model of normal operation was
  built to cover them.
- **Phase I rule, fixed before fitting:** a reference batch was removed
  if T² or Q exceeded its 99% limit for more than 10% of its time
  points; the model was refitted once, with no further iterations.
- **Result:** 6 batches were removed. Four spent 21–51 h with the base
  pump at maximum (39, 61, 67, 73), and the second component of the
  first model was mostly these batches. The other two (9, 30) were
  normal low-activity batches at the edge of the first component; they
  crossed only because the theoretical T² limit was too tight for
  correlated samples.
- **Refit check:** on the refitted model, batches 48 and 51 would fail a
  second pass. They were kept in the reference, as the refit-once rule
  states, since removing them would keep peeling off the edges of normal
  variation.

![Phase I review on the first model: share of each reference batch’s
time beyond the 99% limit.](../figures/pca_phase1_all_train.png)

### Data arrangement and variables

- **Unfolding:** observation-wise. Each variable was standardized
  against the reference trajectory (mean and SD across reference batches
  at each 0.1 h time point, SD floored at its 10th percentile, at least
  half the reference batches present). PCA was then run on rows = batch
  × time, so that T² and Q exist at every sample and can be timed
  against onset.
- **Variables:** 13 online measurements were used: base, cooling and
  heating flows (Fb, Fc, Fh), DO2, volume and weight, pH, temperature,
  off-gas CO₂ and O₂, OUR, CER, and PAA flow. Penicillin (the outcome),
  offline measurements, simulator states not measured in a plant
  (substrate, biomass) and calculated heat were excluded. Additionally,
  recipe-set variables that were identical across reference batches for
  more than half the batch (aeration, agitation, pressure, water, oil,
  acid flow, sugar feed) carry no information about normal variation and
  were dropped. Sugar feed was dropped at 52%, just over the cut-off.

### Number of components

|  PC | % variance | Broken stick % | Leave-batch-out gain % |
|----:|:-----------|:---------------|:-----------------------|
|   1 | 33.8       | 24.5           | 33.3                   |
|   2 | 14.3       | 16.8           | 13.8                   |
|   3 | 11.2       | 12.9           | 10.6                   |
|   4 | 8.6        | 10.4           | 5.9                    |

Final model (after Phase I). Leave-batch-out gain: variance each
component explains in a reference batch left out of the fit.

The broken-stick rule gave one component, as PC2 (14.3%) fell below the
broken-stick value (16.8%). This had been decided in advance as the rule
to follow if PC2 fell below the line after the refit. PC1 represents
metabolic activity: CER, CO₂ and OUR load negatively, and off-gas O₂ and
DO2 positively. It was unchanged by the Phase I removals. Before them,
PC2 was the base-pump and volume direction carried by the removed
batches; after them, it became the temperature loop. The leave-batch-out
gains tracked the in-sample gains for every component, so nothing
appeared overfitted; however, that check did not decide k here.

![Batch-mean scores of the reference batches by control strategy. The
strategies overlap, so one pooled model is
reasonable.](../figures/pca_strategy_all_train.png)

### Limits and alarm rule

- **Pre-registered:** theoretical 99% limits (T² from the F
  distribution, Q from Box’s approximation): T² 6.64, Q 35.6. Empirical
  99th percentiles of the reference: T² 7.48, Q 40.8. Alarm: 3
  consecutive samples beyond a limit, T² or Q.
- **Why this failed:** 18/45 reference batches and 19/27 normal test
  batches alarmed. A 99% limit per sample is not a 99% limit per batch:
  each batch has about 1,150 correlated samples, so a run of three
  somewhere is likely.
- **Revision (primary):** the same run rule was kept, with limits set at
  the batch level. For each reference batch, the highest level it held
  for three consecutive samples was taken, and the limit was set at the
  97.5th percentile of these across the 45 reference batches. This gave
  T² 11.35 and Q 90.0. The limits used only reference batches, so the 27
  normal test batches remained an out-of-sample check.
- **Timing:** first alarm compared with onset. Events: 88 h, as in M1.
  Faults: the fault reference signal. Classes: before onset, at onset (0
  to +4 h), late, missed.

*Code:* `R/10_pca_model.R`, `R/11_pca_limits.R`, `R/12_pca_monitoring.R`

## Results

| Method | Normal test flagged | Events, first alarm −2 to +4 h | Faults, first alarm 0 to +4 h |
|:---|:---|:---|:---|
| M1: univariate charts | 10/27 | 1/10 | 8/10 |
| M2: PCA, per-sample 99% limits | 19/27 | 3/10 | 6/10 |
| M2: PCA, batch-calibrated (primary) | 9/27 | 7/10 | 6/10 |

M1 vs M2. M1’s batch flag rule differs (share of time out above the
worst reference batch); timing compares first alarms directly.

### The 90 h event

| Batch | Strategy | M1 first alarm (h) | M2 first alarm (h) | M2 statistic | M2 alarm in 88–92 h |
|---:|:---|:---|:---|:---|:---|
| 6 | recipe | 26.4 | 90.4 | Q | yes |
| 18 | recipe | 86.2 | 90.6 | Q | yes |
| 27 | recipe | 10.4 | 90.6 | both | yes |
| 32 | operator | 50.6 | 86.0 | Q | yes |
| 42 | operator | 14.2 | 23.2 | T2 | yes |
| 44 | operator | 11.4 | missed |  | no |
| 64 | apc_raman | missed | 89.2 | Q | yes |
| 68 | apc_raman | 10.2 | 87.4 | Q | yes |
| 70 | apc_raman | 50.6 | 88.0 | Q | yes |
| 89 | apc_raman | 132.8 | missed |  | no |

Event batches, onset 88 h. M2 = batch-calibrated limits.

![T² and Q from 40 to 140 h. Gray: reference batches; colour: event
batches; dashed: batch-calibrated limit; dotted: 88
h.](../figures/pca_event_trajectories_all_train_k1_batch.png)

- Q rose two to three orders of magnitude between 88 and 92 h in the
  event batches, far beyond anything in the reference. Therefore, Q
  carried the detection, and T² added little.
- 5 batches alarmed at onset. Batches 32 and 68 alarmed 2.0 and 0.6 h
  before 88 h. The M1 zoom (`R/09_event_zoom.R`) showed the event
  batches oscillating from about 86 h, so these are early detections of
  the same event rather than unrelated alarms. The −2 h allowance in the
  summary was set after seeing these two results; under the
  pre-registered classes, they count as “before onset”.
- Batch 42 alarmed at 23 h, as in M1.
- **Missed: 44 and 89.** Batch 89 is a mild event, where Q crossed the
  limit only once or twice. On the other hand, batch 44 was clearly
  abnormal (Q above 1,000 three times between 89 and 91 h), but every
  spike was a single sample because the event oscillates. The run rule
  that removes single-sample noise also removed this.

![Batch 44 (missed), 64 (detected) and 89 (missed), 80–100 h. Dashed:
batch-calibrated limit.](../figures/pca_event_runrule_44_64_89.png)

### Faults 91–100

| Batch | Onset (h) | M1 first alarm (h) | M2 first alarm (h) | M2 statistic |
|------:|----------:|:-------------------|:-------------------|:-------------|
|    91 |        20 | 20.0               | 20.4               | T2           |
|    92 |        80 | 80.0               | 140.6              | Q            |
|    93 |        70 | 0.2                | 75.0               | Q            |
|    94 |        20 | 20.0               | 20.4               | both         |
|    95 |        20 | 20.0               | 20.4               | T2           |
|    96 |        70 | 50.4               | 78.2               | Q            |
|    97 |        20 | 20.0               | 20.4               | T2           |
|    98 |        80 | 80.0               | 140.8              | Q            |
|    99 |        20 | 20.0               | 20.4               | both         |
|   100 |        20 | 20.0               | 20.4               | both         |

Fault batches (batch 100 also has the 90 h event). Results in
results/fault_detection.csv.

The six faults starting at 20 h were caught within 0.4 h. Faults 93 and
96 (onset 70 h) were 5–8 h late, and faults 92 and 98 (onset 80 h) were
about 60 h late. In M1, the pH chart caught both of the latter at 80 h
and nothing else did, so these were determined to be pH faults. pH
barely loads on PC1, so a pH shift goes to Q, and Q sums the squared
deviations over 13 variables. Therefore, a single variable must be about
9–10 SD off to cross the limit alone, against 3 SD on a pH chart. The
fault reference column is 0/1 only, so the fault type was inferred from
M1 rather than read from a label.

### Near-misses and out-of-sample checks

| Batch | Group | Known | Flagged | First alarm (h) |
|---:|:---|:---|:---|:---|
| 7 | phase I removed | pH excursion from 161 h | yes | 160.4 |
| 9 | phase I removed | Low activity (PC1 edge) | yes | 152.0 |
| 20 | phase I removed | T spike at about 90 h | yes | 87.8 |
| 30 | phase I removed | Low activity (PC1 edge) | yes | 163.2 |
| 39 | phase I removed | Base pump at max 29 h | no | missed |
| 61 | phase I removed | Near-miss of the event; base pump at max 22 h | no | missed |
| 67 | phase I removed | Base pump at max 51 h | yes | 77.0 |
| 73 | phase I removed | Base pump at max 45 h | yes | 38.6 |
| 66 | reference (in sample) | Near the CER threshold, no event | yes | 89.8 |
| 69 | reference (in sample) | Base pump at max 31 h | no | missed |
| 17 | test | Near the CER threshold, no event | yes | 145.2 |
| 75 | test | Base pump near max for about 50 h | yes | 113.8 |

Batches with a known feature. Phase I removed and test batches are out
of sample; reference batches are in sample.

- Batches 7 and 20 were caught at their known excursions (160 h and 87.8
  h), out of sample.
- Batches 61 and 39 were not flagged. Their Phase I removal came from
  the tight theoretical T² limit, and under the calibrated limits the
  model treated them as normal. The strain in batch 61 was mainly in pH
  (below 6.3 from 79 to 89 h), which the model barely weights; this is
  the same dilution seen with the pH faults.
- Batch 17 alarmed only at 145 h, not near 88 h. Batch 66 alarmed at
  89.8 h, in sample.
- Batch 75, a normal test batch with the base pump near maximum for
  about 50 h, was the most persistent false alarm (Q beyond the limit
  12% of the time).

## Conclusion

The purpose of this milestone was to determine whether a multivariate
model could detect the 90 h event when it happens. Overall, four
conclusions were drawn:

1.  **PCA detected the event when it happened.** The M1 charts saw the
    event batches as different, while PCA saw the event itself. This was
    the result the milestone was asking for.
2.  **It did not improve specificity.** About a third of normal test
    batches alarmed, as in M1. The in-sample rate (4/45) was much lower
    than the out-of-sample rate, because the reference trajectory and
    the model were fitted on the reference batches.
3.  **Multivariate monitoring diluted single-variable faults.** The pH
    faults showed why univariate charts on critical controlled variables
    should remain alongside the model.
4.  **The run rule is a trade-off.** It removed single-sample noise and,
    with it, oscillating disturbances such as batch 44.

### Future Work

A rule such as 3 of 5 samples, or an EWMA on Q, would likely catch batch
44. However, choosing one now would mean fitting the rule to the answer,
so it is left for a fresh test on new data. Additionally, the
sensitivity runs (recipe-only reference; k = 2) are set up in the code
and could be reported in a future revision.

## Limitations

- Simulated data: results show the method, not plant performance.
- The limits were revised after the first monitoring run. The revision
  used only reference batches and is reported with the original, but it
  is not a pre-registered result.
- Event onset is fixed at 88 h for all event batches; the true onset
  varies by about 2 h.
- Phase I removed two normal low-activity batches (9, 30) because of the
  tight T² limit, which narrows PC1; low-activity test batches may alarm
  more as a result.
- Volume and weight are near-duplicates, so volume carries about double
  weight in the model.
- Recipe-set variables are dropped, so the model cannot see faults
  acting only through them.

## Decisions record

[`docs/m2_decisions.md`](../docs/m2_decisions.md) lists every choice,
when it was made, and the one revision.

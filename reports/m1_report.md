# M1: The unlabeled 90 h event and univariate control charts
Gabriela Rovi
2026-11-27

> **All data in this report is simulated.** It comes from the IndPenSim
> benchmark, not from a real plant.

## Summary

- Eleven of the 100 batches were found to show a sharp dissolved-oxygen
  (DO2) crash at about 90 h that no label column in the dataset marks.
  Ten of them were normal-operation batches, and one was a fault batch.
- The affected batches produced more CO₂ before the event: their carbon
  evolution rate (CER) was higher at similar oxygen uptake, and they
  were already oscillating hours before the observed disturbance.
- At the scheduled aeration step (90.2 h in every batch), these batches
  crashed. DO2 and pH dropped within one sample, the base pump reached
  its maximum for 1–1.5 h, and pH took about 2 h to recover.
- Univariate control charts flagged most of these batches as unusual,
  but before the event happened rather than when it happened.
  Additionally, they alarmed on 10 of 27 normal test batches.
- Therefore, M2 was set up to test whether multivariate monitoring (PCA
  with Hotelling’s T² and Q) could detect the event itself with fewer
  false alarms.

## Purpose

The purpose of this first milestone was twofold:

1.  To characterize an unlabeled disturbance that was found while
    exploring the data.
2.  To set a univariate monitoring baseline for it, which the
    multivariate model in M2 would then have to beat.

## Data

- **Source:** IndPenSim, a simulated 100,000 L fed-batch penicillin
  fermentation (Goldrick et al., 2015; 2019). Dataset DOI
  [10.17632/pdnjz7zz5x.2](https://doi.org/10.17632/pdnjz7zz5x.2),
  license [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The
  data was subset and transformed here; raw files are not in this
  repository.
- **Batches:** 1–30 recipe-driven, 31–60 operator-controlled, 61–90
  advanced process control using Raman, 91–100 with labeled faults. Data
  is sampled every 0.2 h.
- **Event batches:** batches whose DO2 drops below 6 mg/L between 80 and
  110 h (`R/03_screen_variables.R`): 6, 18, 27, 32, 42, 44, 64, 68, 70,
  89 and 100.
- **Split** (`splits/batch_split.csv`, seed 20261031): within each
  control strategy, two-thirds train and one-third test. Event batches
  form their own test group (batch 100 stays with the faults), so no
  model learns from them. Result: 53 train, 27 normal test, 10 event, 10
  fault.

## The 90 h event

### What happens

![Time relative to the aeration step at 90.2 h (dashed line). Black:
event batches; gray: no-event batches.](../figures/event_90h_zoom.png)

Every batch received the same aeration step, from 60 to 75 L/h at 90.2
h. In the no-event batches it caused only a small blip. On the other
hand, in the event batches three phases were observed:

- **Before the step**, from at least 86 h, the event batches were
  already unstable: oxygen uptake (OUR), the CER/OUR ratio, base flow
  (Fb) and pH oscillated where the other batches were flat.
- **At the step**, DO2 crashed, OUR spiked, the CER/OUR ratio dropped
  and pH fell from 6.5 to about 6.1, all within one 0.2 h sample. At
  this resolution, their order could not be resolved.
- **After the step**, base flow, the pH controller’s output, rose to its
  maximum within about 0.4 h and stayed there for 1–1.5 h. pH took about
  2 h to recover.

| Batch | Aeration step (h) | DO2 minimum (h) | DO2 minimum (mg/L) | Lag (h) |
|------:|------------------:|----------------:|:-------------------|--------:|
|     6 |              90.2 |            90.4 | 2.58               |     0.2 |
|    18 |              90.2 |            90.2 | 3.28               |     0.0 |
|    27 |              90.2 |            90.4 | 2.90               |     0.2 |
|    32 |              90.2 |            88.0 | 3.09               |    -2.2 |
|    42 |              90.2 |            90.4 | 2.61               |     0.2 |
|    44 |              90.2 |            90.0 | 1.00               |    -0.2 |
|    64 |              90.2 |            88.0 | 4.29               |    -2.2 |
|    68 |              90.2 |            90.2 | 2.69               |     0.0 |
|    70 |              90.2 |            90.2 | 2.94               |     0.0 |
|    89 |              90.2 |            90.0 | 2.83               |    -0.2 |

Aeration step vs DO2 minimum in the 10 normal-operation event batches.
Negative lag: DO2 minimum before the step.

In 8 of 10 batches, the DO2 minimum fell within one sample of the step.
However, batches 32 and 64 bottomed out 2.2 h *before* it, and batch 64
also had the shallowest dip. Therefore, the step may not be the only
trigger.

*Code:* `R/09_event_zoom.R`

### Which batches get it

![Per-batch mean OUR and CER, 70–88 h. Points colored by control
strategy; batches near the boundary
labeled.](../figures/event_90h_pre_activity.png)

Before the event (70–88 h), the event batches had a higher CER: median
1.55 vs 1.41 (Wilcoxon p = 3.3 × 10<sup>-7</sup>). The groups barely
overlapped, as the lowest event batch sat at 1.51 and only 2 no-event
batches reached that level. OUR was also higher on average (p = 4.0 ×
10<sup>-4</sup>), but its ranges overlapped widely. Additionally, the
event occurred in all three control strategies. The hypothesis was
generated and tested on the same batches, so this result is exploratory;
the held-out batches in M2 were the first independent check.

The batches near the boundary showed that the effect is graded. Batch 89
had the event with the lowest CER of the group, while batches 66 and 17
sat at the same level without it. Batch 61 (CER 1.50) showed strain
without the crash: its pH stayed below 6.3 from 79 to 89 h, and its base
pump spent 22 h at maximum, against a median of 3 h.

*Code:* `R/05_event_90h_test.R` (boxplot and tests), `R/09_event_zoom.R`
(base-pump hours)

### Working hypothesis

The working hypothesis was that batches with high CO₂ production strain
the pH loop before 90 h, and that the aeration step then pushes them
over: the base pump saturates and pH falls until the disturbance passes.
This is an association in simulated data, not a confirmed mechanism. OUR
and the CER/OUR ratio are calculated from the off-gas balance, so their
spikes at the step may partly be calculation artifacts. On the other
hand, DO2, pH and base flow are direct measurements, and they tell the
same story.

## Can univariate control charts see it?

### Method

The charts were organized by control loop, for two reasons:

1.  pH and temperature (T) are controlled variables, so they were given
    fixed limits.
2.  Base flow (Fb, the pH controller’s output), DO2 and CER follow a
    trajectory through the batch, so they were given time-varying
    limits.

- **Reference:** 16 recipe training batches were used. Two batches with
  unlabeled excursions were excluded as Phase I clean-up: batch 7 (pH,
  161–206 h) and batch 20 (temperature, about 90 h).
- **Fixed limits:** mean ± 3 SD after 50 h of start-up.
- **Time-varying limits:** mean ± 3 SD across reference batches at each
  0.1 h point, with at least 10 reference batches per point. The SD is
  floored at its 10th percentile, and the lower limit at 0.
- **Batch-level alarm:** a batch was flagged for a variable when its
  share of time outside the limits exceeded that of the worst reference
  batch, and flagged overall if any variable flagged it.
- **Timing:** the first point outside the limits, compared with onset:
  88 h for events, the earliest DO2 minimum among the event batches (32
  and 64); the fault reference signal for faults.

*Code:* `R/06_control_charts_fixed.R`, `R/07_control_charts_varying.R`,
`R/08_detection_timing.R`

![Reference batches for pH and T, with the two excluded
batches.](../figures/reference_pH_T_phase1.png)

![Time-varying limits for Fb, DO2 and CER, with an event batch (44) and
a fault batch (93).](../figures/varying_limits_Fb_DO2_CER.png)

### Results

| Group         | All five charts | Without Fb |
|:--------------|:----------------|:-----------|
| Normal (test) | 10/27           | 7/27       |
| 90 h event    | 9/10            | 6/10       |
| Faults 91–100 | 10/10           | 10/10      |

Batches flagged by the end of the batch.

| Group         | Before onset | After onset | Missed |
|:--------------|-------------:|------------:|-------:|
| 90 h event    |            8 |           1 |      1 |
| Faults 91–100 |            2 |           8 |      0 |

First alarm relative to onset, for flagged batches.

- **The event was not detected when it happened.** 7 of the 10 event
  batches first alarmed 37–78 h before onset, which is consistent with
  these batches being different all along. Batch 18 alarmed at 86.2 h,
  during the instability before the step. Only batch 89 alarmed after
  onset, 45 h late, and batch 64 was missed.
- **Normal batches alarmed often:** 10 of 27 with all five charts, and 7
  of 27 without Fb.

### Base flow: controller effort, not noise

Most Fb alarms on normal batches were long stretches at high base flow,
spread evenly across the three control strategies. Fb is the pH
controller’s output, so these stretches show the controller working hard
to hold pH. Therefore, a separate check was performed, counting the
hours at the base-pump maximum (Fb ≥ 224 L/h) in each no-event batch:

| Batch | Hours at maximum | CER 70–88 h | Role  | Strategy  |
|------:|-----------------:|:------------|:------|:----------|
|     7 |             54.0 | 1.45        | train | recipe    |
|    67 |             50.8 | 1.40        | train | apc_raman |
|    73 |             45.4 | 1.48        | train | apc_raman |
|    69 |             31.2 | 1.39        | train | apc_raman |
|    39 |             29.4 | 1.39        | train | operator  |
|    75 |             28.6 | 1.39        | test  | apc_raman |
|    61 |             21.6 | 1.50        | train | apc_raman |

No-event batches with more than 10 h at the base-pump maximum (median
across all no-event batches: 3.2 h).

The check found batch 7, which had already been excluded on other
grounds, and this supports its use as a screen. Most of these batches
had ordinary CER, so base-pump saturation has more than one cause. Five
of the seven were Raman-APC batches; with so few batches, this is an
observation rather than a finding. The training batches on this list
were carried forward as review candidates for the M2 reference set.

*Code:* `R/09_event_zoom.R`

## Faults 91–100 (secondary)

All ten fault batches were flagged, with or without Fb. Eight alarmed at
the first sample after the fault started, which is consistent with
sudden faults. The other two (93 and 96) alarmed earlier for unrelated
reasons, so their response after onset could not be measured here.

## Limitations

- **Simulated data.** Results describe the IndPenSim simulator, not a
  real process.
- **Exploratory hypothesis.** The CER difference was found and tested on
  the same batches.
- **Event definition.** Event batches were identified by a DO2 threshold
  chosen during exploration, not by a dataset label.
- **In-sample threshold.** The batch-level threshold comes from the same
  reference batches that set the limits, which makes it optimistic.
- **End-of-batch rule.** The share-of-time rule can only be judged when
  a batch ends; timing here is the first point outside limits, not
  real-time detection.
- **Small, recipe-only reference.** 16 recipe batches set limits that
  are applied to operator and Raman-APC batches.
- **One variable at a time.** The charts can’t distinguish a high base
  flow that matches high CO₂ production from one that doesn’t.

## Conclusion

The purpose of this milestone was to characterize the unlabeled 90 h
event and to set a univariate baseline for detecting it. The event was
characterized as a crash at the scheduled aeration step in batches with
high CO₂ production, and the univariate charts were shown to flag these
batches early but not at the event itself, with a high false-alarm rate.
In the end, this baseline set the bar for M2.

### Future Work

The next milestone (M2) applies PCA to the normal training batches,
monitored with Hotelling’s T² and Q. Before fitting, the reference set
and the treatment of the event batches will be fixed and recorded. The
questions to be answered are:

1.  Does T² or Q detect the event at 90 h, rather than only flagging the
    batch as different?
2.  Does it pick up the milder cases (66, 17, 61)?
3.  Does it do this with far fewer than 10 of 27 normal batches alarmed?

## References

- Goldrick S., Ştefan A., Lovett D., Montague G., Lennox B. (2015). The
  development of an industrial-scale fed-batch fermentation simulation.
  *Journal of Biotechnology*, 193:70–82.
- Goldrick S., Duran-Villalobos C.A., Jankauskas K., Lovett D., Farid
  S.S., Lennox B. (2019). Modern day monitoring and control challenges
  outlined on an industrial-scale benchmark fermentation process.
  *Computers & Chemical Engineering*.
  doi:10.1016/j.compchemeng.2019.05.037

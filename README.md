# UX experimentation platform

Synthetic study by Elliot Cassem. The rows are a seeded draw, not human participants, not a client engagement, and not a shipped product. `analysis.py` writes `outputs/key_figures.md`. That file is embedded below unchanged, and the tests reject the README if a figure in this page is missing from it.

## Question

Does Variant A (larger targets, plain-language labels, one question at a time) raise task success relative to the current flow, and relative to a visual-only refresh (Variant B)? For whom?

## Answer

Ship Variant A.

The claim of at least 5 percentage points is not supported.

The ship rule in `RESEARCH_PLAN.md` is met. The Newcombe interval for Variant A minus control is `+4.10 to +12.03 pp`, the error, time, and SUS guardrails are clear (one-sided p = 1.000), and the assistive-tech point estimate is non-negative. That same interval opens at `+4.10 pp`, below the pre-registered minimum of 5 percentage points. With the realized arm sizes, power for a 5-point lift from 0.52 is 69.31%, and the minimum detectable lift at 80% power is `+5.68 pp`.

Variant A minus Variant B on task success is `+3.56 pp` (Newcombe 95% CI `-0.45 to +7.54 pp`, p = 0.082). The SUS mean difference is 5.06 (Cohen's d 0.46). Median time difference `-0.40 s` (p = 0.649), mean error difference `-0.058` (p = 0.174), and SEQ mean difference 0.05 (p = 0.437) leave the two redesigns together on those three outcomes.

## Charts

![Task success by variant, with Wilson 95% intervals. The axis does not start at zero.](charts/task_success.png)

![Median time, mean errors, mean SUS, and mean SEQ by variant.](charts/secondary_metrics.png)

![Variant A minus control task-success uplift by segment, with Newcombe intervals.](charts/segment_uplift.png)

![Exploratory Variant A minus control uplift by device, with Newcombe intervals.](charts/device_uplift.png)

![Sequential z-statistic for Variant A versus control, with the spending boundary and the naive 5% line.](charts/sequential_path.png)

`outputs/charts.png` puts task success, the segment uplift, the sequential path, and mean SUS on one page. Solid vertical line on the uplift charts: no difference. Dashed vertical line: the 5 pp hypothesis. On the sequential chart, the dotted line is the naive two-sided 5% critical value (z = 1.96).

## How to read the result

**Task success.** Variant A minus control is `+8.08 pp` (chi-square 15.80 on 1 df, p = 7.06e-05). The Yates sensitivity is p = 8.37e-05, which is the p-value the starter script printed. Variant B minus control is `+4.53 pp` (p = 0.025). The decision interval is the Newcombe interval, not the per-arm Wilson intervals.

**Who it is for.** New users are the segment that stays significant after Holm adjustment (`+10.06 pp`, Holm p = 0.005). Assistive tech has the largest point estimate (`+14.64 pp`, raw p = 0.037, Holm p = 0.112). The variant-by-segment likelihood-ratio test is p = 0.749 on 6 df, so this draw does not establish that the segment effects differ. Returning (`+5.69 pp`) and low bandwidth (`+4.19 pp`) have intervals that include no difference. No segment point estimate versus control is negative, and no segment shows Holm-significant harm.

**Low bandwidth.** Absolute success on Variant A is 48.31% (n=118), against 44.12% (n=136) on control and 53.08% (n=130) on Variant B. The A-versus-control interval is `-7.99 to +16.22 pp`. Median time on Variant A in that segment is 74.45 s, next to 78.20 s for new users, 76.65 s for returning users, and 87.90 s for assistive tech. Median time on Variant A is lower than control in every segment, including low bandwidth. The simulator's time distribution depends on variant only, and the medians follow that. The follow-up is a later sample sized for this segment.

**Devices.** Mobile is `+9.49 pp` (Holm p = 9.10e-04). Desktop (`+5.87 pp`) and tablet (`+5.42 pp`) have wider intervals that include both no difference and the overall `+8.08 pp`. The simulator has no device term. Mobile is the precise slice because it holds most of the sample.

**CUPED.** Theta is 0.0405. The starter divisor mismatch produces 0.0406. Variance reduction is 0.66%. The adjusted Variant A minus control difference is `+7.84 pp` (Welch 95% CI `+3.88 to +11.80 pp`). A control-only theta gives `+7.83 pp`. CUPED does not move the ship rule or the five-point claim. The covariate was built to be weak, and the reduction says so.

**Sequential replay.** This is a replay on enrollment order, not a live interim analysis. At information 0.25, z = -0.80 (p = 0.421). At 0.50, z = 2.57 against a boundary of 2.77, and the naive p = 0.010 would have stopped while the spending boundary would not. At 0.75, z = 3.90 against a boundary of 2.30, so the O'Brien-Fleming boundary is crossed. The reported test still uses the full sample: final z = 3.97, p = 7.06e-05. An interim look crossed the O'Brien-Fleming boundary. A naive p < 0.05 rule would have stopped at an interim look.

**Assignment and calibration.** The sample-ratio alarm did not fire (chi-square 0.78, p = 0.677). The largest arm deviation is -0.67 pp. Zero linear predictors were clipped. Control's mean success probability was 50.13% and the sample came in at 50.08%.

**Logistic model.** This is a sensitivity check, not the decision estimand. The Variant A odds ratio is 1.38 (p = 1.02e-04) after segment, device, and pre-engagement. Odds ratios are not percentage points.

## What to take forward

Ship Variant A against control under the written rule, and keep the five-point minimum marked as open. Prefer Variant A over Variant B when SUS is part of the decision; task success alone does not separate them. Keep the large targets and plain language. The assistive-tech estimate is the largest and it is too imprecise to call a larger effect established (n = 99 and n = 98, Holm p = 0.112). Size the next low-bandwidth sample from the width of `-7.99 to +16.22 pp` rather than from a performance finding this file does not contain. In a live study, use the spending boundary. The 0.50 look is the worked example of a naive stop. The moderated-session plan in `QUAL_PROTOCOL.md` was not run: there are no quotes and no qualitative findings.

## Reproduce

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python analysis.py
pytest -q
```

`python analysis.py` can be run from any working directory. It writes `data/experiment.csv`, `outputs/metrics.json`, `outputs/key_figures.md`, `outputs/charts.png`, and the files in `charts/`. Open `prototype/index.html` in a browser for the Variant A task flow. Package versions are pinned in `requirements.txt` and listed in the specification table.

## Executed figures

## Specification constants

These are inputs to the simulator and the analysis plan. They are not estimates.

| Input | Value |
| --- | --- |
| Author | Elliot Cassem |
| Rows | 3,600 |
| Seed | 42 |
| Assignment | control 0.34, Variant A 0.33, Variant B 0.33 |
| Segments | new 0.42, returning 0.38, assistive tech 0.08, low bandwidth 0.12 |
| Devices | mobile 0.62, desktop 0.30, tablet 0.08 |
| Success intercepts | control 0.52, Variant A 0.61, Variant B 0.58 |
| Segment shifts | new -0.06, returning 0.05, assistive tech -0.03, low bandwidth -0.09 |
| Extra success probability for assistive tech on Variant A | 0.10 |
| Covariate slope on the success probability | 0.04 |
| Success probability clip | 0.02 to 0.97 |
| Time lognormal mu | control 4.60, other variants 4.35, sigma 0.45 |
| Error Poisson mean | control 1.80, other variants 1.10 |
| SUS normal mean (sd 11) | control 58, Variant A 74, Variant B 69 |
| SEQ normal mean (sd 1.2), clipped to 1-7 | control 4.1, other variants 5.6 |
| Two-sided alpha | 0.05 |
| Power target | 0.80 |
| Pre-registered minimum effect | 5 percentage points, from 0.52 to 0.57 |
| Sample-ratio alarm threshold | p < 0.001 |
| Sequential looks | 4 looks at information 0.25, 0.50, 0.75, 1.00 |
| Qualitative plan | 8 sessions in each of 4 segments (not run) |
| Prototype target size | 44 px |
| External SUS average drawn on the chart | 68 (not estimated here) |
| Naive two-sided 5% critical z | 1.96 |
| Python | 3.12.3 |
| numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, statsmodels 0.15.0, matplotlib 3.11.2 | pinned in requirements.txt |

## Arm summary

| Variant | n | Task success | Wilson 95% CI | Median time | Mean errors | Mean SUS | Mean SEQ |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| Control | 1,242 | 50.08% | 47.30% to 52.86% | 102.85 s | 1.799 | 58.10 | 4.08 |
| Variant A | 1,164 | 58.16% | 55.31% to 60.96% | 78.25 s | 1.078 | 74.09 | 5.56 |
| Variant B | 1,194 | 54.61% | 51.77% to 57.41% | 78.65 s | 1.137 | 69.03 | 5.51 |

## Contrasts on task success

- Variant A minus control: +8.08 pp (Newcombe 95% CI +4.10 to +12.03 pp; chi-square 15.80 on 1 df, p = 7.06e-05; Yates p = 8.37e-05).
- Variant B minus control: +4.53 pp (Newcombe 95% CI +0.56 to +8.47 pp; chi-square 5.00 on 1 df, p = 0.025; Yates p = 0.028).
- Variant A minus Variant B: +3.56 pp (Newcombe 95% CI -0.45 to +7.54 pp; chi-square 3.03 on 1 df, p = 0.082; Yates p = 0.089).

## CUPED

- Theta 0.0405. The starter divisor mismatch would have produced theta 0.0406.
- Variance reduction 0.66%.
- Adjusted Variant A minus control +7.84 pp (Welch 95% CI +3.88 to +11.80 pp).
- Control-only theta 0.0420; adjusted difference +7.83 pp (Welch 95% CI +3.87 to +11.80 pp).

## Secondary outcomes, Variant A minus control

- Median time difference -24.60 s (Mann-Whitney p = 1.89e-45).
- Mean error difference -0.721 (Mann-Whitney p = 2.61e-44; Welch 95% CI -0.817 to -0.624).
- SUS mean difference 15.99 (Welch p = 9.09e-221; Cohen's d 1.44; Welch 95% CI 15.10 to 16.88).
- SEQ mean difference 1.47 (Mann-Whitney p = 2.97e-163).

## Secondary outcomes, Variant A minus Variant B

- Median time difference -0.40 s (Mann-Whitney p = 0.649).
- Mean error difference -0.058 (Mann-Whitney p = 0.174).
- SUS mean difference 5.06 (Welch p = 7.37e-28; Cohen's d 0.46).
- SEQ mean difference 0.05 (Mann-Whitney p = 0.437).

## Segment estimates, Variant A minus control

| Segment | n A | n control | Success A | Success control | Uplift | Newcombe 95% CI | Raw p | Holm p |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| New | 515 | 528 | 54.76% | 44.70% | +10.06 pp | +3.99 to +16.02 pp | 0.001 | 0.005 |
| Returning | 432 | 480 | 63.19% | 57.50% | +5.69 pp | -0.67 to +11.97 pp | 0.079 | 0.159 |
| Assistive tech | 99 | 98 | 65.66% | 51.02% | +14.64 pp | +0.88 to +27.64 pp | 0.037 | 0.112 |
| Low bandwidth | 118 | 136 | 48.31% | 44.12% | +4.19 pp | -7.99 to +16.22 pp | 0.504 | 0.504 |

## Device estimates, Variant A minus control (exploratory)

| Device | n A | n control | Uplift | Newcombe 95% CI | Raw p | Holm p |
| --- | ---: | ---: | ---: | --- | ---: | ---: |
| Mobile | 687 | 759 | +9.49 pp | +4.34 to +14.56 pp | 3.03e-04 | 9.10e-04 |
| Desktop | 377 | 364 | +5.87 pp | -1.27 to +12.94 pp | 0.108 | 0.215 |
| Tablet | 100 | 119 | +5.42 pp | -7.75 to +18.31 pp | 0.424 | 0.424 |

## Absolute task success by segment and variant

| Segment | Control | Variant A | Variant B |
| --- | --- | --- | --- |
| New | 44.70% (n=528) | 54.76% (n=515) | 48.51% (n=505) |
| Returning | 57.50% (n=480) | 63.19% (n=432) | 61.23% (n=472) |
| Assistive tech | 51.02% (n=98) | 65.66% (n=99) | 56.32% (n=87) |
| Low bandwidth | 44.12% (n=136) | 48.31% (n=118) | 53.08% (n=130) |

## Median task time by segment and variant

Seconds. These medians are descriptive. The pre-registered time test is the overall Mann-Whitney test, not a test inside each segment.

| Segment | Control | Variant A | Variant B |
| --- | ---: | ---: | ---: |
| New | 107.40 s | 78.20 s | 81.40 s |
| Returning | 98.50 s | 76.65 s | 76.80 s |
| Assistive tech | 108.55 s | 87.90 s | 79.90 s |
| Low bandwidth | 105.85 s | 74.45 s | 75.40 s |

## Assignment

- Control: n=1,242, share 34.50%, expected 34.00%, deviation +0.50 pp.
- Variant A: n=1,164, share 32.33%, expected 33.00%, deviation -0.67 pp.
- Variant B: n=1,194, share 33.17%, expected 33.00%, deviation +0.17 pp.
- Sample-ratio chi-square 0.78, p = 0.677. The p < 0.001 alarm did not fire.
- Variant by segment balance: chi-square 3.11 on 6 df, p = 0.795.
- Variant by device balance: chi-square 7.37 on 4 df, p = 0.118.

## Simulator calibration

- Linear predictors clipped at the probability bounds: 0.
- Overall mean success probability 55.28%; observed success 54.19%.
- Control: expected 50.13%, observed 50.08%.
- Variant A: expected 60.09%, observed 58.16%.
- Variant B: expected 55.94%, observed 54.61%.

## Power at the pre-registered 5-point effect

- Unpooled normal sample size 1553.14 per group (1,554 rounded up).
- statsmodels Cohen's h 0.1005 gives 1555.72 (1,556 rounded up).
- Starter shortcut, recomputed: 1565.49 using z = 1.96 and 0.84 with the control variance only. Nearest integer 1,565 (the constant the starter wrote when statsmodels was missing). Ceiling 1,566.
- Power for a 5-point lift from 0.52 at the realized n of 1,164 and 1,242: 69.31%.
- Minimum detectable lift at 80% power with those arm sizes: +5.68 pp.

## Sequential replay

| Information | Realized fraction | n A | n control | z | Boundary | Nominal alpha | p | Crosses boundary | Naive p < 0.05 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| 0.25 | 0.2504 | 288 | 315 | -0.80 | 3.92 | 8.86e-05 | 0.421 | no | no |
| 0.50 | 0.5001 | 585 | 618 | 2.57 | 2.77 | 0.006 | 0.010 | no | yes |
| 0.75 | 0.7500 | 889 | 914 | 3.90 | 2.30 | 0.022 | 9.70e-05 | yes | yes |
| 1.00 | 1.0000 | 1,164 | 1,242 | 3.97 | 2.04 | 0.041 | 7.06e-05 | yes | yes |

An interim look crossed the O'Brien-Fleming boundary.

A naive p < 0.05 rule would have stopped at an interim look.

## Logistic sensitivity

- Variant A odds ratio 1.38 (p = 1.02e-04), adjusted for segment, device, and pre-engagement.
- Variant B odds ratio 1.21 (p = 0.018) in the same model.
- Variant-by-segment interaction likelihood-ratio chi-square 3.46 on 6 df, p = 0.749.

## Decision

Ship Variant A.

The claim of at least 5 percentage points is not supported.

Primary interval lower bound is above 0.

Guardrails are clear.

Assistive-tech uplift is non-negative.

No segment point estimate is negative.

No segment shows Holm-significant harm.

- Guardrail one-sided p, more errors on Variant A: 1.000.
- Guardrail one-sided p, slower on Variant A: 1.000.
- Guardrail one-sided p, lower SUS on Variant A: 1.000.

## Files

| Path | Role |
| --- | --- |
| `analysis.py` | Seeded draw, tests, CUPED, power, sequential boundaries, charts |
| `data/experiment.csv` | The 3,600-row synthetic study |
| `outputs/metrics.json` | Full machine-readable report |
| `outputs/key_figures.md` | The tables embedded above |
| `charts/` | Figures used in this README |
| `RESEARCH_PLAN.md` | Estimand, decision rule, and what the simulator does |
| `QUAL_PROTOCOL.md` | Session protocol only; no sessions were run |
| `prototype/index.html` | Accessible Variant A task flow |
| `tests/` | Ties the CSV, the report, the charts, and this README together |

Copyright Elliot Cassem. MIT license. See `LICENSE`.

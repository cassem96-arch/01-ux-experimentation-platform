# Research plan

Synthetic study by Elliot Cassem. This document is the analysis specification for a seeded simulation. It is not a registration of a study with human participants, and it is not client work.

## Question

Does Variant A (larger targets, plain-language labels, progressive disclosure) raise task success relative to control, and relative to a visual-only refresh (Variant B)? For whom?

## Hypothesis

Variant A raises task success by at least 5 percentage points versus control, and no segment is harmed.

## Primary estimand

Difference in the task-success probability, Variant A minus control.

## Decision rule

Ship Variant A only if all three are true:

1. The two-sided 95% confidence interval for the primary risk difference excludes 0 in favor of Variant A (lower bound above 0).
2. No guardrail breach on errors, time, or SUS.
3. The assistive-tech segment's Variant A minus control success difference is greater than or equal to 0.

The "at least 5 percentage points" sentence is a separate claim. It is confirmed only if that same interval has a lower bound of at least 5 percentage points. The ship rule can be met when the stronger claim is not.

## Metrics and tests

- Task success, per arm: Wilson 95% interval, using the standard-normal 0.975 quantile.
- Primary test: uncorrected chi-square on the 2×2 table of arm by success (Variant A versus control). Yates correction is reported only as a sensitivity check, because the default correction in some libraries does not match the z-test used for sequential looks.
- Decision interval: Newcombe hybrid-score 95% interval for the risk difference, without a continuity correction.
- Time: median seconds. Two-sided Mann–Whitney U for the comparison. The guardrail is the one-sided test that Variant A is slower.
- Errors: mean count. Two-sided Mann–Whitney U. The guardrail is the one-sided test that Variant A produces more errors.
- SUS: mean. Welch t-test. Cohen's d uses the pooled standard deviation. The guardrail is the one-sided test that Variant A's mean is lower.
- SEQ: mean and median. Two-sided Mann–Whitney U. SEQ is not a guardrail.

A guardrail breaches only when its one-sided test of harm is significant at 5%. Mann–Whitney uses SciPy's default tie correction. Task time is rounded to one decimal in the simulator, and error counts are integers, so ties are expected.

Per-arm Wilson intervals describe each arm. They are not the decision interval.

## Design that the simulator actually runs

`analysis.py` draws 3,600 rows with seed 42.

- Assignment is simple random: control 34%, Variant A 33%, Variant B 33%. It is not blocked and not stratified. A sample-ratio check compares the realized counts with those probabilities. The alarm threshold is a chi-square p-value below 0.001, because a 5% test is sensitive to trivial imbalances at this sample size. Segment and device balance are chi-square tests of independence with assignment.
- Segment and device are independent of assignment and of each other. Segment probabilities: new 42%, returning 38%, assistive tech 8%, low bandwidth 12%. Device probabilities: mobile 62%, desktop 30%, tablet 8%.
- The outcome model is in `analysis.py` (`DGP`). Variant intercepts, segment shifts, the assistive-tech extra on Variant A, and the covariate slope are simulator settings, not estimates.
- There is no attrition and no item missingness. Every row has a success, time, error count, SUS, and SEQ.
- `pre_engagement` is drawn before the outcome and is the CUPED covariate.

## Heterogeneous effects

For each segment, the analysis estimates the Variant A minus control risk difference and a Newcombe interval, plus an uncorrected chi-square p-value. Holm adjustment is applied across the four segment p-values. Intervals are not multiplicity-adjusted.

Device splits are exploratory. Their three p-values are Holm-adjusted only within that family.

A logistic regression of success on variant, segment, device, and pre-engagement, and a likelihood-ratio test of the variant-by-segment interaction, are sensitivity analyses. The decision estimand stays the unadjusted risk difference. Post-hoc power is not reported. Power at the realized sample size is reported only for the pre-registered 5-point effect.

## CUPED

Theta is Cov(Y, X) / Var(X), with both moments using the sample divisor (n − 1), fit on all participants. The starter script divided a sample covariance by a population variance. The corrected theta is the one used here. A control-only theta is stored as a sensitivity check.

Adjusted outcome: Y − theta × (X − mean X). Variance reduction: 1 − Var(Y adjusted) / Var(Y). The adjusted Variant A minus control difference uses a Welch interval on the adjusted outcomes.

## Power

Target: 80% power at a two-sided 5% test to detect 57% versus 52% success. The reported sample size is the unpooled normal approximation:

n = (z_{1−α/2} + z_{1−β})² × (p1(1−p1) + p2(1−p2)) / (p1−p2)²

A Cohen's h calculation from statsmodels is reported next to it. The starter `metrics.json` used 1,565 because statsmodels was missing and the script substituted a coarser control-variance shortcut (z = 1.96 and 0.84). This analysis computes the sample size. It does not keep that constant.

Achieved power and the minimum detectable effect use the realized Variant A and control sample sizes and the same 5-point alternative. They are design diagnostics.

## Sequential monitoring

Do not stop early because a raw p-value is below 0.05. Four looks, at 25%, 50%, 75%, and 100% information, use the Lan–DeMets alpha-spending function that approximates O'Brien–Fleming:

α(t) = 2 − 2Φ(z_{1−α/2} / √t)

at two-sided α = 0.05. Boundaries are the critical values whose null crossing probability equals α(t). The test statistics are multivariate normal with Corr(Z_i, Z_j) = √(t_i / t_j) for i ≤ j.

Information for the primary contrast is n_A × n_C / (n_A + n_C), computed on simulated enrollment order (`participant_id`). Variant B does not add information to that contrast.

The simulator writes the sample in one batch. The script replays the rule on prefixes of that sample. The replay conditions on the study running to the end, so it is a methods check, not a live interim analysis.

## Qualitative pairing

Eight moderated sessions per segment. The protocol is `QUAL_PROTOCOL.md`. No session was run. This project contains no quotes and no qualitative findings.

## Risks

A first exposure can look better than a later one (novelty). Low absolute success in the low-bandwidth segment can be a base-rate or performance problem rather than a smaller treatment effect; the estimate's interval has to be read before that claim is made. Four segment tests need the Holm adjustment. CUPED only helps when the covariate predicts the outcome. Variant B can move ratings without moving task success, so success, time, errors, SUS, and SEQ are reported separately.

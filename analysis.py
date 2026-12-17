"""Synthetic UX experiment: simulate, test, and chart.

Author: Elliot Cassem.

The 3,600-row study is drawn from a seeded model. It is not a record of
human participants, a client engagement, or a shipped product. Estimates in
outputs/metrics.json are computed from that draw. Simulator settings live in
DGP and are labeled as inputs wherever they are reported.

Run from any working directory:

    python analysis.py
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from scipy.optimize import brentq
from scipy.stats import multivariate_normal, norm
from statsmodels.stats.power import NormalIndPower
from statsmodels.stats.proportion import proportion_effectsize

ROOT = Path(__file__).resolve().parent
DATA_PATH = ROOT / "data" / "experiment.csv"
OUTPUT_DIR = ROOT / "outputs"
CHART_DIR = ROOT / "charts"

N_PARTICIPANTS = 3600
SEED = 42
ALPHA = 0.05
POWER_TARGET = 0.80
BASELINE_RATE = 0.52
ALTERNATIVE_RATE = 0.57
MDE_PP = 5.0
SRM_ALARM_P = 0.001
INFORMATION_FRACTIONS = (0.25, 0.50, 0.75, 1.00)
SUS_EXTERNAL_BENCHMARK = 68

VARIANT_ORDER = ("control", "variant_a", "variant_b")
SEGMENT_ORDER = ("new", "returning", "assistive_tech", "low_bandwidth")
DEVICE_ORDER = ("mobile", "desktop", "tablet")

VARIANT_LABELS = {
    "control": "Control",
    "variant_a": "Variant A",
    "variant_b": "Variant B",
}
SEGMENT_LABELS = {
    "new": "New",
    "returning": "Returning",
    "assistive_tech": "Assistive tech",
    "low_bandwidth": "Low bandwidth",
}
DEVICE_LABELS = {"mobile": "Mobile", "desktop": "Desktop", "tablet": "Tablet"}

# Outcome model. These are simulator settings, not measured effects.
DGP = {
    "assignment_p": {"control": 0.34, "variant_a": 0.33, "variant_b": 0.33},
    "segment_p": {
        "new": 0.42,
        "returning": 0.38,
        "assistive_tech": 0.08,
        "low_bandwidth": 0.12,
    },
    "device_p": {"mobile": 0.62, "desktop": 0.30, "tablet": 0.08},
    "base_success": {"control": 0.52, "variant_a": 0.61, "variant_b": 0.58},
    "segment_adjustment": {
        "new": -0.06,
        "returning": 0.05,
        "assistive_tech": -0.03,
        "low_bandwidth": -0.09,
    },
    "assistive_tech_extra_on_a": 0.10,
    "covariate_slope": 0.04,
    "success_clip": [0.02, 0.97],
    "time_lognormal_mu": {"control": 4.6, "other": 4.35},
    "time_lognormal_sigma": 0.45,
    "error_poisson_mean": {"control": 1.8, "other": 1.1},
    "sus_mean": {"control": 58.0, "variant_a": 74.0, "variant_b": 69.0},
    "sus_sd": 11.0,
    "seq_mean": {"control": 4.1, "other": 5.6},
    "seq_sd": 1.2,
    "seq_clip": [1.0, 7.0],
    "sus_clip": [0.0, 100.0],
}

COLORS = {"control": "#5C6B73", "variant_a": "#0072B2", "variant_b": "#E69F00"}
Z_CRIT = float(norm.ppf(1.0 - ALPHA / 2.0))


def simulate(n: int = N_PARTICIPANTS, seed: int = SEED):
    """Draw the study. RNG order matches the seeded starter script."""
    rng = np.random.default_rng(seed)
    variants = rng.choice(
        list(VARIANT_ORDER),
        n,
        p=[DGP["assignment_p"][v] for v in VARIANT_ORDER],
    )
    segment = rng.choice(
        list(SEGMENT_ORDER),
        n,
        p=[DGP["segment_p"][s] for s in SEGMENT_ORDER],
    )
    device = rng.choice(
        list(DEVICE_ORDER),
        n,
        p=[DGP["device_p"][d] for d in DEVICE_ORDER],
    )
    pre_covariate = rng.normal(0, 1, n)

    base = DGP["base_success"]
    seg_adj = DGP["segment_adjustment"]
    linear = np.array(
        [base[v] + seg_adj[s] for v, s in zip(variants, segment)], dtype=float
    )
    linear += np.where(
        (variants == "variant_a") & (segment == "assistive_tech"),
        DGP["assistive_tech_extra_on_a"],
        0.0,
    )
    linear += DGP["covariate_slope"] * pre_covariate
    lo, hi = DGP["success_clip"]
    n_clipped = int(np.sum((linear < lo) | (linear > hi)))
    probability = np.clip(linear, lo, hi)

    success = (rng.random(n) < probability).astype(int)
    time_s = np.round(
        rng.lognormal(
            mean=np.where(variants == "control", DGP["time_lognormal_mu"]["control"], DGP["time_lognormal_mu"]["other"]),
            sigma=DGP["time_lognormal_sigma"],
        ),
        1,
    )
    errors = rng.poisson(
        np.where(variants == "control", DGP["error_poisson_mean"]["control"], DGP["error_poisson_mean"]["other"])
    )
    sus_mean = np.where(
        variants == "control",
        DGP["sus_mean"]["control"],
        np.where(variants == "variant_a", DGP["sus_mean"]["variant_a"], DGP["sus_mean"]["variant_b"]),
    )
    sus = np.clip(rng.normal(sus_mean, DGP["sus_sd"]), *DGP["sus_clip"]).round(1)
    seq_mean = np.where(variants == "control", DGP["seq_mean"]["control"], DGP["seq_mean"]["other"])
    seq = np.clip(rng.normal(seq_mean, DGP["seq_sd"]), *DGP["seq_clip"]).round(1)

    frame = pd.DataFrame(
        {
            "participant_id": [f"SYN-{i:04d}" for i in range(n)],
            "variant": variants,
            "segment": segment,
            "device": device,
            "pre_engagement": pre_covariate.round(3),
            "task_success": success,
            "time_s": time_s,
            "errors": errors,
            "sus": sus,
            "seq": seq,
            "synthetic": True,
        }
    )
    draw = {"probability": probability, "n_clipped": n_clipped, "n": n, "seed": seed}
    return frame, draw


def wilson_interval(successes: int, n: int, z: float = Z_CRIT) -> list[float]:
    if n <= 0:
        raise ValueError("Wilson interval needs a positive sample size")
    phat = successes / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (phat + z2 / (2.0 * n)) / denom
    margin = z * math.sqrt(phat * (1.0 - phat) / n + z2 / (4.0 * n * n)) / denom
    return [float(center - margin), float(center + margin)]


def holm(pvalues: dict[str, float]) -> dict[str, float]:
    """Holm step-down adjusted p-values, monotone and capped at 1."""
    ordered = sorted(pvalues.items(), key=lambda item: (item[1], item[0]))
    m = len(ordered)
    adjusted: dict[str, float] = {}
    running = 0.0
    for index, (name, pvalue) in enumerate(ordered):
        running = max(running, min(1.0, (m - index) * float(pvalue)))
        adjusted[name] = running
    return adjusted


def cohens_d(treatment: np.ndarray, reference: np.ndarray) -> float:
    treatment = np.asarray(treatment, dtype=float)
    reference = np.asarray(reference, dtype=float)
    n1, n0 = len(treatment), len(reference)
    v1 = float(treatment.var(ddof=1))
    v0 = float(reference.var(ddof=1))
    pooled = math.sqrt(((n1 - 1) * v1 + (n0 - 1) * v0) / (n1 + n0 - 2))
    if pooled == 0:
        raise ValueError("Cohen's d is undefined when the pooled variance is 0")
    return float((treatment.mean() - reference.mean()) / pooled)


def welch_difference(treatment: np.ndarray, reference: np.ndarray) -> dict:
    treatment = np.asarray(treatment, dtype=float)
    reference = np.asarray(reference, dtype=float)
    n1, n0 = len(treatment), len(reference)
    diff = float(treatment.mean() - reference.mean())
    v1 = float(treatment.var(ddof=1))
    v0 = float(reference.var(ddof=1))
    se = math.sqrt(v1 / n1 + v0 / n0)
    df_num = (v1 / n1 + v0 / n0) ** 2
    df_den = (v1 / n1) ** 2 / (n1 - 1) + (v0 / n0) ** 2 / (n0 - 1)
    df = df_num / df_den
    critical = float(stats.t.ppf(1.0 - ALPHA / 2.0, df))
    test = stats.ttest_ind(treatment, reference, equal_var=False)
    return {
        "difference": diff,
        "se": float(se),
        "df": float(df),
        "ci": [diff - critical * se, diff + critical * se],
        "t": float(test.statistic),
        "p": float(test.pvalue),
    }


def proportion_contrast(treatment: np.ndarray, reference: np.ndarray) -> dict:
    """Risk difference, Newcombe interval, chi-square, and the pooled z-test."""
    from statsmodels.stats.proportion import confint_proportions_2indep

    y1 = np.asarray(treatment, dtype=int)
    y0 = np.asarray(reference, dtype=int)
    n1, n0 = int(len(y1)), int(len(y0))
    if n1 == 0 or n0 == 0:
        raise ValueError("Both arms need observations")
    k1, k0 = int(y1.sum()), int(y0.sum())
    p1, p0 = k1 / n1, k0 / n0
    diff = float(p1 - p0)
    newcombe = confint_proportions_2indep(
        k1, n1, k0, n0, method="newcombe", compare="diff", correction=False, alpha=ALPHA
    )
    wald = confint_proportions_2indep(
        k1, n1, k0, n0, method="wald", compare="diff", correction=False, alpha=ALPHA
    )
    table = np.array([[n0 - k0, k0], [n1 - k1, k1]], dtype=float)
    chi2, p_chi, dof, expected = stats.chi2_contingency(table, correction=False)
    chi2_yates, p_yates, _, _ = stats.chi2_contingency(table, correction=True)
    pooled = (k1 + k0) / (n1 + n0)
    se = math.sqrt(pooled * (1.0 - pooled) * (1.0 / n1 + 1.0 / n0))
    if se == 0:
        raise ValueError("Pooled standard error is 0")
    z = diff / se
    return {
        "n_treatment": n1,
        "n_reference": n0,
        "successes_treatment": k1,
        "successes_reference": k0,
        "rate_treatment": float(p1),
        "rate_reference": float(p0),
        "risk_difference": diff,
        "newcombe_ci": [float(newcombe[0]), float(newcombe[1])],
        "wald_ci": [float(wald[0]), float(wald[1])],
        "chi2": float(chi2),
        "chi2_df": int(dof),
        "chi2_p": float(p_chi),
        "chi2_yates": float(chi2_yates),
        "chi2_yates_p": float(p_yates),
        "min_expected_cell": float(np.min(expected)),
        "pooled_z": float(z),
        "pooled_z_p": float(2.0 * norm.sf(abs(z))),
    }


def mean_ci(values: np.ndarray) -> list[float]:
    values = np.asarray(values, dtype=float)
    n = len(values)
    mean = float(values.mean())
    se = float(values.std(ddof=1) / math.sqrt(n))
    critical = float(stats.t.ppf(1.0 - ALPHA / 2.0, n - 1))
    return [mean - critical * se, mean + critical * se]


def cuped(outcome: np.ndarray, covariate: np.ndarray) -> dict:
    """CUPED with matching sample divisors.

    The starter script divided a sample covariance (divisor n − 1) by a
    population variance (divisor n), which inflates theta by n / (n − 1).
    """
    outcome = np.asarray(outcome, dtype=float)
    covariate = np.asarray(covariate, dtype=float)
    var_x = float(np.var(covariate, ddof=1))
    if var_x == 0:
        raise ValueError("CUPED covariate has zero variance")
    cov = float(np.cov(outcome, covariate, ddof=1)[0, 1])
    theta = cov / var_x
    theta_mismatched = cov / float(np.var(covariate, ddof=0))
    adjusted = outcome - theta * (covariate - covariate.mean())
    var_y = float(np.var(outcome, ddof=1))
    var_adj = float(np.var(adjusted, ddof=1))
    return {
        "theta": float(theta),
        "theta_ddof_mismatch": float(theta_mismatched),
        "variance_reduction": float(1.0 - var_adj / var_y),
        "adjusted": adjusted,
    }


def n_per_group_unpooled(p1: float, p0: float, alpha: float = ALPHA, power: float = POWER_TARGET) -> float:
    z_alpha = norm.ppf(1.0 - alpha / 2.0)
    z_beta = norm.ppf(power)
    variance = p1 * (1.0 - p1) + p0 * (1.0 - p0)
    return float((z_alpha + z_beta) ** 2 * variance / (p1 - p0) ** 2)


def achieved_power(p1: float, p0: float, n1: int, n0: int, alpha: float = ALPHA) -> float:
    se = math.sqrt(p1 * (1.0 - p1) / n1 + p0 * (1.0 - p0) / n0)
    z = (p1 - p0) / se
    critical = norm.ppf(1.0 - alpha / 2.0)
    return float(norm.sf(critical - z) + norm.cdf(-critical - z))


def minimum_detectable_lift(n1: int, n0: int, p0: float = BASELINE_RATE) -> float:
    def gap(delta: float) -> float:
        return achieved_power(p0 + delta, p0, n1, n0) - POWER_TARGET

    return float(brentq(gap, 1e-4, 0.40))


def obrien_fleming_bounds(fractions=INFORMATION_FRACTIONS, alpha: float = ALPHA) -> dict:
    """Lan–DeMets spending boundaries that approximate O'Brien–Fleming."""
    fractions = np.asarray(fractions, dtype=float)
    k = len(fractions)
    z_alpha = float(norm.ppf(1.0 - alpha / 2.0))

    def spent(fraction: float) -> float:
        return float(2.0 - 2.0 * norm.cdf(z_alpha / math.sqrt(fraction)))

    alpha_spent = [spent(float(t)) for t in fractions]
    corr = np.empty((k, k))
    for i in range(k):
        for j in range(k):
            corr[i, j] = math.sqrt(min(fractions[i], fractions[j]) / max(fractions[i], fractions[j]))

    bounds: list[float] = []
    for i, target_spent in enumerate(alpha_spent):
        target_inside = 1.0 - target_spent

        def inside(critical: float, i=i, bounds=bounds) -> float:
            criticals = np.array(bounds + [critical], dtype=float)
            dim = i + 1
            prob = multivariate_normal.cdf(
                criticals,
                mean=np.zeros(dim),
                cov=corr[:dim, :dim],
                lower_limit=-criticals,
                maxpts=250_000,
                abseps=1e-8,
                releps=1e-8,
            )
            return float(prob)

        critical = float(brentq(lambda c: inside(c) - target_inside, 0.5, 8.0))
        bounds.append(critical)

    # The multivariate CDF used to solve the boundary jitters in the sixth
    # decimal. Four decimals is enough for every crossing in this study.
    bounds = [round(b, 4) for b in bounds]
    return {
        "method": "Lan-DeMets alpha-spending approximation to O'Brien-Fleming",
        "alpha": alpha,
        "information_fractions": [float(t) for t in fractions],
        "alpha_spent": [round(a, 8) for a in alpha_spent],
        "z_boundary": bounds,
        "nominal_alpha": [round(float(2.0 * norm.sf(b)), 8) for b in bounds],
    }


def _pooled_z(successes_a: float, n_a: int, successes_c: float, n_c: int):
    if n_a < 2 or n_c < 2:
        return None
    p_a = successes_a / n_a
    p_c = successes_c / n_c
    pooled = (successes_a + successes_c) / (n_a + n_c)
    se2 = pooled * (1.0 - pooled) * (1.0 / n_a + 1.0 / n_c)
    if se2 <= 0:
        return None
    info = (n_a * n_c) / (n_a + n_c)
    return (p_a - p_c) / math.sqrt(se2), info, n_a, n_c


def sequential_replay(frame: pd.DataFrame, bounds: dict) -> dict:
    """Replay four looks on enrollment order. This is not a live interim analysis."""
    primary = frame[frame["variant"].isin(["control", "variant_a"])].sort_values("participant_id")
    is_a = (primary["variant"] == "variant_a").to_numpy()
    outcome = primary["task_success"].to_numpy(dtype=float)
    cum_a = np.cumsum(is_a)
    cum_c = np.cumsum(~is_a)
    cum_sa = np.cumsum(np.where(is_a, outcome, 0.0))
    cum_sc = np.cumsum(np.where(~is_a, outcome, 0.0))

    final = _pooled_z(cum_sa[-1], int(cum_a[-1]), cum_sc[-1], int(cum_c[-1]))
    if final is None:
        raise ValueError("Sequential replay could not score the final look")
    _, info_final, _, _ = final

    path = []
    looks = []
    next_tick = 0.02
    look_index = 0
    targets = bounds["information_fractions"]
    for i in range(len(primary)):
        scored = _pooled_z(cum_sa[i], int(cum_a[i]), cum_sc[i], int(cum_c[i]))
        if scored is None:
            continue
        z, info, n_a, n_c = scored
        fraction = info / info_final
        if fraction + 1e-12 >= next_tick or i == len(primary) - 1:
            path.append(
                {
                    "information_fraction": float(fraction),
                    "z": float(z),
                    "n_a": int(n_a),
                    "n_c": int(n_c),
                }
            )
            next_tick = float(fraction) + 0.02
        if look_index < len(targets) and fraction + 1e-9 >= targets[look_index]:
            boundary = bounds["z_boundary"][look_index]
            p_value = float(2.0 * norm.sf(abs(z)))
            looks.append(
                {
                    "information_fraction": targets[look_index],
                    "realized_fraction": float(fraction),
                    "z": float(z),
                    "z_boundary": float(boundary),
                    "nominal_alpha": bounds["nominal_alpha"][look_index],
                    "alpha_spent": bounds["alpha_spent"][look_index],
                    "p": p_value,
                    "naive_p_lt_05": bool(p_value < ALPHA),
                    "crosses_boundary": bool(abs(z) >= boundary),
                    "n_a": int(n_a),
                    "n_c": int(n_c),
                }
            )
            look_index += 1

    if look_index != len(targets):
        raise ValueError("Sequential replay did not record every planned look")

    early = [look for look in looks if look["information_fraction"] < 1.0 and look["crosses_boundary"]]
    naive_early = [look for look in looks if look["information_fraction"] < 1.0 and look["naive_p_lt_05"]]
    return {
        "note": (
            "Retrospective replay on simulated enrollment order. "
            "The sample is generated in one batch, so this conditions on running to the end."
        ),
        "bounds": bounds,
        "path": path,
        "looks": looks,
        "would_have_stopped_early": bool(early),
        "naive_rule_would_have_stopped_early": bool(naive_early),
        "final_crosses_boundary": bool(looks[-1]["crosses_boundary"]),
    }


def logistic_sensitivity(frame: pd.DataFrame) -> dict:
    formula_main = (
        "task_success ~ C(variant, Treatment(reference='control'))"
        " + C(segment, Treatment(reference='new'))"
        " + C(device, Treatment(reference='mobile'))"
        " + pre_engagement"
    )
    formula_interaction = (
        "task_success ~ C(variant, Treatment(reference='control'))"
        " * C(segment, Treatment(reference='new'))"
        " + C(device, Treatment(reference='mobile'))"
        " + pre_engagement"
    )
    main = smf.logit(formula_main, data=frame).fit(disp=False, maxiter=100)
    interaction = smf.logit(formula_interaction, data=frame).fit(disp=False, maxiter=100)
    if not main.mle_retvals.get("converged", False) or not interaction.mle_retvals.get("converged", False):
        raise RuntimeError("Logistic sensitivity model did not converge")
    lr = float(2.0 * (interaction.llf - main.llf))
    df = int(round(interaction.df_model - main.df_model))
    params = {}
    for name in main.params.index:
        params[str(name)] = {
            "coef": float(main.params[name]),
            "odds_ratio": float(math.exp(main.params[name])),
            "p": float(main.pvalues[name]),
        }
    return {
        "role": "Sensitivity analysis. The decision estimand is the unadjusted risk difference.",
        "n": int(main.nobs),
        "converged": True,
        "main_effects": params,
        "interaction_lr": lr,
        "interaction_df": df,
        "interaction_p": float(stats.chi2.sf(lr, df)),
    }


def _arm_summary(group: pd.DataFrame) -> dict:
    successes = int(group["task_success"].sum())
    n = int(len(group))
    sus_ci = mean_ci(group["sus"].to_numpy())
    seq_ci = mean_ci(group["seq"].to_numpy())
    error_ci = mean_ci(group["errors"].to_numpy())
    return {
        "n": n,
        "successes": successes,
        "success_rate": successes / n,
        "wilson_ci": wilson_interval(successes, n),
        "median_time_s": float(group["time_s"].median()),
        "mean_time_s": float(group["time_s"].mean()),
        "mean_errors": float(group["errors"].mean()),
        "errors_ci": error_ci,
        "sus_mean": float(group["sus"].mean()),
        "sus_ci": sus_ci,
        "seq_mean": float(group["seq"].mean()),
        "seq_median": float(group["seq"].median()),
        "seq_ci": seq_ci,
    }


def _mannwhitney(treatment: np.ndarray, reference: np.ndarray) -> dict:
    two = stats.mannwhitneyu(treatment, reference, alternative="two-sided")
    greater = stats.mannwhitneyu(treatment, reference, alternative="greater")
    return {
        "u": float(two.statistic),
        "p": float(two.pvalue),
        "one_sided_p_treatment_greater": float(greater.pvalue),
    }


def build_report(frame: pd.DataFrame, draw: dict) -> dict:
    if len(frame) != draw["n"]:
        raise ValueError("Draw size and frame size differ")
    if not bool(frame["synthetic"].all()):
        raise ValueError("Every row must be marked synthetic")

    summary = {
        variant: _arm_summary(frame[frame["variant"] == variant]) for variant in VARIANT_ORDER
    }

    contrasts = {
        "variant_a_vs_control": proportion_contrast(
            frame.loc[frame["variant"] == "variant_a", "task_success"],
            frame.loc[frame["variant"] == "control", "task_success"],
        ),
        "variant_b_vs_control": proportion_contrast(
            frame.loc[frame["variant"] == "variant_b", "task_success"],
            frame.loc[frame["variant"] == "control", "task_success"],
        ),
        "variant_a_vs_variant_b": proportion_contrast(
            frame.loc[frame["variant"] == "variant_a", "task_success"],
            frame.loc[frame["variant"] == "variant_b", "task_success"],
        ),
    }

    def slice_pair(column: str, level: str, outcome: str):
        treatment = frame.loc[(frame[column] == level) & (frame["variant"] == "variant_a"), outcome]
        reference = frame.loc[(frame[column] == level) & (frame["variant"] == "control"), outcome]
        return treatment.to_numpy(), reference.to_numpy()

    segment_rows = []
    for segment in SEGMENT_ORDER:
        y1, y0 = slice_pair("segment", segment, "task_success")
        row = proportion_contrast(y1, y0)
        row["segment"] = segment
        segment_rows.append(row)
    segment_holm = holm({row["segment"]: row["chi2_p"] for row in segment_rows})
    for row in segment_rows:
        row["holm_p"] = segment_holm[row["segment"]]

    device_rows = []
    for device in DEVICE_ORDER:
        y1, y0 = slice_pair("device", device, "task_success")
        row = proportion_contrast(y1, y0)
        row["device"] = device
        device_rows.append(row)
    device_holm = holm({row["device"]: row["chi2_p"] for row in device_rows})
    for row in device_rows:
        row["holm_p"] = device_holm[row["device"]]

    cells = []
    for segment in SEGMENT_ORDER:
        for variant in VARIANT_ORDER:
            group = frame[(frame["segment"] == segment) & (frame["variant"] == variant)]
            cells.append({"segment": segment, "variant": variant, **_arm_summary(group)})

    secondary = {}
    for left, right, key in (
        ("variant_a", "control", "variant_a_vs_control"),
        ("variant_b", "control", "variant_b_vs_control"),
        ("variant_a", "variant_b", "variant_a_vs_variant_b"),
    ):
        a = frame[frame["variant"] == left]
        b = frame[frame["variant"] == right]
        sus = welch_difference(a["sus"].to_numpy(), b["sus"].to_numpy())
        sus["cohens_d"] = cohens_d(a["sus"].to_numpy(), b["sus"].to_numpy())
        sus_worse = stats.ttest_ind(a["sus"].to_numpy(), b["sus"].to_numpy(), equal_var=False, alternative="less")
        secondary[key] = {
            "time": {
                **_mannwhitney(a["time_s"].to_numpy(), b["time_s"].to_numpy()),
                "median_treatment": float(a["time_s"].median()),
                "median_reference": float(b["time_s"].median()),
                "median_difference": float(a["time_s"].median() - b["time_s"].median()),
            },
            "errors": {
                **_mannwhitney(a["errors"].to_numpy(), b["errors"].to_numpy()),
                "mean_treatment": float(a["errors"].mean()),
                "mean_reference": float(b["errors"].mean()),
                "mean_difference": float(a["errors"].mean() - b["errors"].mean()),
                "mean_difference_ci": welch_difference(a["errors"].to_numpy(), b["errors"].to_numpy())["ci"],
            },
            "sus": {**sus, "one_sided_p_treatment_lower": float(sus_worse.pvalue)},
            "seq": {
                **_mannwhitney(a["seq"].to_numpy(), b["seq"].to_numpy()),
                "mean_treatment": float(a["seq"].mean()),
                "mean_reference": float(b["seq"].mean()),
                "mean_difference": float(a["seq"].mean() - b["seq"].mean()),
            },
        }

    y = frame["task_success"].to_numpy()
    x = frame["pre_engagement"].to_numpy()
    cuped_fit = cuped(y, x)
    control_mask = (frame["variant"] == "control").to_numpy()
    var_control = float(np.var(x[control_mask], ddof=1))
    theta_control = float(np.cov(y[control_mask], x[control_mask], ddof=1)[0, 1] / var_control)
    adjusted_control_theta = y - theta_control * (x - x.mean())
    a_mask = (frame["variant"] == "variant_a").to_numpy()
    cuped_effect = welch_difference(cuped_fit["adjusted"][a_mask], cuped_fit["adjusted"][control_mask])
    cuped_effect_control_theta = welch_difference(
        adjusted_control_theta[a_mask], adjusted_control_theta[control_mask]
    )

    counts = [int((frame["variant"] == variant).sum()) for variant in VARIANT_ORDER]
    expected = [DGP["assignment_p"][variant] * len(frame) for variant in VARIANT_ORDER]
    srm_chi2, srm_p = stats.chisquare(counts, expected)
    assignment = []
    for variant, count, expect in zip(VARIANT_ORDER, counts, expected):
        assignment.append(
            {
                "variant": variant,
                "n": count,
                "share": count / len(frame),
                "expected_share": DGP["assignment_p"][variant],
                "deviation_pp": (count / len(frame) - DGP["assignment_p"][variant]) * 100.0,
            }
        )

    def independence(column: str, levels: tuple[str, ...]) -> dict:
        table = pd.crosstab(frame["variant"], frame[column]).reindex(index=list(VARIANT_ORDER), columns=list(levels))
        chi2, p, dof, expected_cells = stats.chi2_contingency(table.to_numpy(), correction=False)
        return {
            "chi2": float(chi2),
            "df": int(dof),
            "p": float(p),
            "min_expected": float(np.min(expected_cells)),
        }

    n_req = n_per_group_unpooled(ALTERNATIVE_RATE, BASELINE_RATE)
    effect_h = float(proportion_effectsize(ALTERNATIVE_RATE, BASELINE_RATE))
    n_statsmodels = float(
        NormalIndPower().solve_power(effect_size=effect_h, power=POWER_TARGET, alpha=ALPHA)
    )
    n_coarse = (1.96 + 0.84) ** 2 * 2.0 * BASELINE_RATE * (1.0 - BASELINE_RATE) / (ALTERNATIVE_RATE - BASELINE_RATE) ** 2
    time_by_segment = []
    for segment in SEGMENT_ORDER:
        entry = {"segment": segment}
        for variant in VARIANT_ORDER:
            subset = frame[(frame["segment"] == segment) & (frame["variant"] == variant)]
            entry[variant] = float(subset["time_s"].median())
        time_by_segment.append(entry)

    n_a = summary["variant_a"]["n"]
    n_c = summary["control"]["n"]
    power = {
        "target_power": POWER_TARGET,
        "alpha": ALPHA,
        "p_alternative": ALTERNATIVE_RATE,
        "p_baseline": BASELINE_RATE,
        "n_unpooled_normal": n_req,
        "n_unpooled_normal_ceil": int(math.ceil(n_req)),
        "cohens_h": effect_h,
        "n_statsmodels_cohens_h": n_statsmodels,
        "n_statsmodels_cohens_h_ceil": int(math.ceil(n_statsmodels)),
        "n_starter_fallback_control_variance": n_coarse,
        "n_starter_fallback_nearest": int(round(n_coarse)),
        "n_starter_fallback_ceil": int(math.ceil(n_coarse)),
        "achieved_power_for_5pp_at_realized_n": achieved_power(ALTERNATIVE_RATE, BASELINE_RATE, n_a, n_c),
        "mde_at_80_power_realized_n": minimum_detectable_lift(n_a, n_c),
        "realized_n_variant_a": n_a,
        "realized_n_control": n_c,
        "post_hoc_power": "not computed",
    }

    bounds = obrien_fleming_bounds()
    sequential = sequential_replay(frame, bounds)
    logit = logistic_sensitivity(frame)

    primary = contrasts["variant_a_vs_control"]
    guard_src = secondary["variant_a_vs_control"]
    guardrails = {
        "errors": {
            "one_sided_p_variant_a_worse": guard_src["errors"]["one_sided_p_treatment_greater"],
            "breach": bool(guard_src["errors"]["one_sided_p_treatment_greater"] < ALPHA),
        },
        "time": {
            "one_sided_p_variant_a_worse": guard_src["time"]["one_sided_p_treatment_greater"],
            "breach": bool(guard_src["time"]["one_sided_p_treatment_greater"] < ALPHA),
        },
        "sus": {
            "one_sided_p_variant_a_worse": guard_src["sus"]["one_sided_p_treatment_lower"],
            "breach": bool(guard_src["sus"]["one_sided_p_treatment_lower"] < ALPHA),
        },
    }
    at = next(row for row in segment_rows if row["segment"] == "assistive_tech")
    ci_low = primary["newcombe_ci"][0]
    guardrails_clear = not any(item["breach"] for item in guardrails.values())
    at_nonnegative = at["risk_difference"] >= 0
    decision = {
        "ship_variant_a": bool(ci_low > 0 and guardrails_clear and at_nonnegative),
        "primary_ci_lower_bound_above_0": bool(ci_low > 0),
        "guardrails_clear": bool(guardrails_clear),
        "assistive_tech_uplift_nonnegative": bool(at_nonnegative),
        "hypothesis_at_least_5pp_confirmed": bool(ci_low >= MDE_PP / 100.0),
        "any_segment_point_estimate_negative": bool(any(row["risk_difference"] < 0 for row in segment_rows)),
        "any_segment_significant_harm_holm": bool(
            any(row["risk_difference"] < 0 and row["holm_p"] < ALPHA for row in segment_rows)
        ),
        "guardrails": guardrails,
    }

    probability = np.asarray(draw["probability"], dtype=float)
    calibration = {"n_clipped_linear_predictor": int(draw["n_clipped"]), "by_variant": {}}
    calibration["overall_expected"] = float(probability.mean())
    calibration["overall_observed"] = float(frame["task_success"].mean())
    for variant in VARIANT_ORDER:
        mask = (frame["variant"] == variant).to_numpy()
        calibration["by_variant"][variant] = {
            "expected": float(probability[mask].mean()),
            "observed": float(frame.loc[mask, "task_success"].mean()),
        }

    import matplotlib as mpl
    import scipy
    import statsmodels

    report = {
        "synthetic": True,
        "author": "Elliot Cassem",
        "seed": draw["seed"],
        "n": int(draw["n"]),
        "disclaimer": (
            "Synthetic seeded simulation. Not human participants, not client work, "
            "and not evidence of a shipped product."
        ),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "statsmodels": statsmodels.__version__,
            "matplotlib": mpl.__version__,
        },
        "dgp": DGP,
        "summary": summary,
        "contrasts": contrasts,
        "secondary": secondary,
        "segments": segment_rows,
        "devices": device_rows,
        "cells": cells,
        "median_time_by_segment": time_by_segment,
        "cuped": {
            "theta": cuped_fit["theta"],
            "theta_ddof_mismatch": cuped_fit["theta_ddof_mismatch"],
            "variance_reduction": cuped_fit["variance_reduction"],
            "adjusted_risk_difference": cuped_effect,
            "theta_control_only": theta_control,
            "adjusted_risk_difference_control_theta": cuped_effect_control_theta,
        },
        "assignment": {
            "arms": assignment,
            "chi2": float(srm_chi2),
            "p": float(srm_p),
            "alarm_p_threshold": SRM_ALARM_P,
            "alarm": bool(srm_p < SRM_ALARM_P),
            "segment_balance": independence("segment", SEGMENT_ORDER),
            "device_balance": independence("device", DEVICE_ORDER),
        },
        "power": power,
        "sequential": sequential,
        "logistic_sensitivity": logit,
        "calibration": calibration,
        "decision": decision,
        "external_sus_benchmark": SUS_EXTERNAL_BENCHMARK,
        "naive_two_sided_critical_z": Z_CRIT,
    }
    report = py(report)
    validate(report)
    json.dumps(report, allow_nan=False)
    return report


def validate(report: dict) -> None:
    if report["n"] != N_PARTICIPANTS or report["seed"] != SEED:
        raise AssertionError("Seed or sample size changed")
    if sum(report["summary"][v]["n"] for v in VARIANT_ORDER) != N_PARTICIPANTS:
        raise AssertionError("Arm sizes do not sum to the sample")
    primary = report["contrasts"]["variant_a_vs_control"]
    lo, hi = primary["newcombe_ci"]
    if not (lo <= primary["risk_difference"] <= hi):
        raise AssertionError("Newcombe interval does not cover the estimate")
    if abs(primary["chi2"] - primary["pooled_z"] ** 2) > 1e-6:
        raise AssertionError("Chi-square and pooled z disagree")
    if abs(primary["chi2_p"] - primary["pooled_z_p"]) > 1e-8:
        raise AssertionError("Chi-square and pooled z p-values disagree")
    ratio = report["cuped"]["theta_ddof_mismatch"] / report["cuped"]["theta"]
    if abs(ratio - (N_PARTICIPANTS / (N_PARTICIPANTS - 1))) > 1e-6:
        raise AssertionError("CUPED divisor bug is not the expected n/(n-1) factor")
    for row in report["segments"] + report["devices"]:
        if row["holm_p"] + 1e-12 < row["chi2_p"]:
            raise AssertionError("Holm p-value fell below the raw p-value")
        if not (row["newcombe_ci"][0] <= row["risk_difference"] <= row["newcombe_ci"][1]):
            raise AssertionError("Subgroup interval does not cover its estimate")
    looks = report["sequential"]["looks"]
    if [look["information_fraction"] for look in looks] != list(INFORMATION_FRACTIONS):
        raise AssertionError("Sequential looks are missing")
    final = looks[-1]
    if abs(final["z"] - primary["pooled_z"]) > 1e-8:
        raise AssertionError("Final sequential z is not the primary z")
    early = any(look["information_fraction"] < 1 and look["crosses_boundary"] for look in looks)
    if early != report["sequential"]["would_have_stopped_early"]:
        raise AssertionError("Early-stopping flag does not match the looks")
    decision = report["decision"]
    expected_ship = (
        decision["primary_ci_lower_bound_above_0"]
        and decision["guardrails_clear"]
        and decision["assistive_tech_uplift_nonnegative"]
    )
    if decision["ship_variant_a"] != expected_ship:
        raise AssertionError("Ship flag does not follow the decision rule")
    if decision["hypothesis_at_least_5pp_confirmed"] != (lo >= MDE_PP / 100.0):
        raise AssertionError("Five-point claim flag does not match the interval")
    if decision["primary_ci_lower_bound_above_0"] != (lo > 0):
        raise AssertionError("Primary CI flag does not match the interval")
    for name, item in decision["guardrails"].items():
        if item["breach"] != (item["one_sided_p_variant_a_worse"] < ALPHA):
            raise AssertionError(f"Guardrail flag mismatch: {name}")


def py(value):
    if isinstance(value, dict):
        return {str(key): py(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [py(item) for item in value]
    if isinstance(value, np.ndarray):
        return [py(item) for item in value.tolist()]
    if isinstance(value, (np.floating, float)):
        out = float(value)
        if not math.isfinite(out):
            raise ValueError("non-finite number in report")
        return out
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def format_p(p: float) -> str:
    if p < 0.001:
        return f"{p:.2e}"
    return f"{p:.3f}"


def pct(rate: float) -> str:
    return f"{100.0 * rate:.2f}%"


def pct_span(low: float, high: float) -> str:
    return f"{100.0 * low:.2f}% to {100.0 * high:.2f}%"


def pp(diff: float) -> str:
    return f"{100.0 * diff:+.2f} pp"


def pp_span(low: float, high: float) -> str:
    return f"{100.0 * low:+.2f} to {100.0 * high:+.2f} pp"


def num(value: float, digits: int) -> str:
    return f"{value:.{digits}f}"


def integer(value: int) -> str:
    return f"{int(value):,}"


def _param(logit: dict, needle: str, interaction: bool) -> dict:
    matches = []
    for name, row in logit["main_effects"].items():
        is_interaction = ":" in name
        if needle in name and is_interaction == interaction:
            matches.append(row)
    if len(matches) != 1:
        raise KeyError(f"Expected one coefficient containing {needle!r}, found {len(matches)}")
    return matches[0]


def render_key_figures(report: dict) -> str:
    """Markdown tables. Every estimate is taken from the report dict."""
    dgp = report["dgp"]
    lines = [
        "## Specification constants",
        "",
        "These are inputs to the simulator and the analysis plan. They are not estimates.",
        "",
        "| Input | Value |",
        "| --- | --- |",
        f"| Author | {report['author']} |",
        f"| Rows | {integer(report['n'])} |",
        f"| Seed | {report['seed']} |",
        "| Assignment | control 0.34, Variant A 0.33, Variant B 0.33 |",
        "| Segments | new 0.42, returning 0.38, assistive tech 0.08, low bandwidth 0.12 |",
        "| Devices | mobile 0.62, desktop 0.30, tablet 0.08 |",
        "| Success intercepts | control 0.52, Variant A 0.61, Variant B 0.58 |",
        "| Segment shifts | new -0.06, returning 0.05, assistive tech -0.03, low bandwidth -0.09 |",
        f"| Extra success probability for assistive tech on Variant A | {dgp['assistive_tech_extra_on_a']:.2f} |",
        f"| Covariate slope on the success probability | {dgp['covariate_slope']:.2f} |",
        "| Success probability clip | 0.02 to 0.97 |",
        "| Time lognormal mu | control 4.60, other variants 4.35, sigma 0.45 |",
        "| Error Poisson mean | control 1.80, other variants 1.10 |",
        "| SUS normal mean (sd 11) | control 58, Variant A 74, Variant B 69 |",
        "| SEQ normal mean (sd 1.2), clipped to 1-7 | control 4.1, other variants 5.6 |",
        f"| Two-sided alpha | {report['power']['alpha']:.2f} |",
        f"| Power target | {report['power']['target_power']:.2f} |",
        "| Pre-registered minimum effect | 5 percentage points, from 0.52 to 0.57 |",
        f"| Sample-ratio alarm threshold | p < {report['assignment']['alarm_p_threshold']:.3f} |",
        "| Sequential looks | 4 looks at information 0.25, 0.50, 0.75, 1.00 |",
        "| Qualitative plan | 8 sessions in each of 4 segments (not run) |",
        "| Prototype target size | 44 px |",
        f"| External SUS average drawn on the chart | {report['external_sus_benchmark']} (not estimated here) |",
        f"| Naive two-sided 5% critical z | {report['naive_two_sided_critical_z']:.2f} |",
        f"| Python | {report['environment']['python']} |",
        f"| numpy {report['environment']['numpy']}, pandas {report['environment']['pandas']}, scipy {report['environment']['scipy']}, statsmodels {report['environment']['statsmodels']}, matplotlib {report['environment']['matplotlib']} | pinned in requirements.txt |",
        "",
        "## Arm summary",
        "",
        "| Variant | n | Task success | Wilson 95% CI | Median time | Mean errors | Mean SUS | Mean SEQ |",
        "| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: |",
    ]
    for variant in VARIANT_ORDER:
        row = report["summary"][variant]
        lines.append(
            "| {label} | {n} | {rate} | {ci} | {time} s | {errors} | {sus} | {seq} |".format(
                label=VARIANT_LABELS[variant],
                n=integer(row["n"]),
                rate=pct(row["success_rate"]),
                ci=pct_span(*row["wilson_ci"]),
                time=num(row["median_time_s"], 2),
                errors=num(row["mean_errors"], 3),
                sus=num(row["sus_mean"], 2),
                seq=num(row["seq_mean"], 2),
            )
        )

    lines += ["", "## Contrasts on task success", ""]
    contrast_names = (
        ("variant_a_vs_control", "Variant A minus control"),
        ("variant_b_vs_control", "Variant B minus control"),
        ("variant_a_vs_variant_b", "Variant A minus Variant B"),
    )
    for key, label in contrast_names:
        row = report["contrasts"][key]
        lines.append(
            f"- {label}: {pp(row['risk_difference'])} "
            f"(Newcombe 95% CI {pp_span(*row['newcombe_ci'])}; "
            f"chi-square {num(row['chi2'], 2)} on {row['chi2_df']} df, p = {format_p(row['chi2_p'])}; "
            f"Yates p = {format_p(row['chi2_yates_p'])})."
        )

    cuped = report["cuped"]
    adj = cuped["adjusted_risk_difference"]
    adj_c = cuped["adjusted_risk_difference_control_theta"]
    lines += [
        "",
        "## CUPED",
        "",
        (
            f"- Theta {num(cuped['theta'], 4)}. "
            f"The starter divisor mismatch would have produced theta {num(cuped['theta_ddof_mismatch'], 4)}."
        ),
        f"- Variance reduction {pct(cuped['variance_reduction'])}.",
        (
            f"- Adjusted Variant A minus control {pp(adj['difference'])} "
            f"(Welch 95% CI {pp_span(*adj['ci'])})."
        ),
        (
            f"- Control-only theta {num(cuped['theta_control_only'], 4)}; "
            f"adjusted difference {pp(adj_c['difference'])} "
            f"(Welch 95% CI {pp_span(*adj_c['ci'])})."
        ),
        "",
        "## Secondary outcomes, Variant A minus control",
        "",
    ]
    sec = report["secondary"]["variant_a_vs_control"]
    lines.append(
        f"- Median time difference {num(sec['time']['median_difference'], 2)} s "
        f"(Mann-Whitney p = {format_p(sec['time']['p'])})."
    )
    lines.append(
        f"- Mean error difference {num(sec['errors']['mean_difference'], 3)} "
        f"(Mann-Whitney p = {format_p(sec['errors']['p'])}; "
        f"Welch 95% CI {num(sec['errors']['mean_difference_ci'][0], 3)} to {num(sec['errors']['mean_difference_ci'][1], 3)})."
    )
    lines.append(
        f"- SUS mean difference {num(sec['sus']['difference'], 2)} "
        f"(Welch p = {format_p(sec['sus']['p'])}; Cohen's d {num(sec['sus']['cohens_d'], 2)}; "
        f"Welch 95% CI {num(sec['sus']['ci'][0], 2)} to {num(sec['sus']['ci'][1], 2)})."
    )
    lines.append(
        f"- SEQ mean difference {num(sec['seq']['mean_difference'], 2)} "
        f"(Mann-Whitney p = {format_p(sec['seq']['p'])})."
    )
    sec_b = report["secondary"]["variant_a_vs_variant_b"]
    lines += [
        "",
        "## Secondary outcomes, Variant A minus Variant B",
        "",
        (
            f"- Median time difference {num(sec_b['time']['median_difference'], 2)} s "
            f"(Mann-Whitney p = {format_p(sec_b['time']['p'])})."
        ),
        (
            f"- Mean error difference {num(sec_b['errors']['mean_difference'], 3)} "
            f"(Mann-Whitney p = {format_p(sec_b['errors']['p'])})."
        ),
        (
            f"- SUS mean difference {num(sec_b['sus']['difference'], 2)} "
            f"(Welch p = {format_p(sec_b['sus']['p'])}; Cohen's d {num(sec_b['sus']['cohens_d'], 2)})."
        ),
        (
            f"- SEQ mean difference {num(sec_b['seq']['mean_difference'], 2)} "
            f"(Mann-Whitney p = {format_p(sec_b['seq']['p'])})."
        ),
        "",
        "## Segment estimates, Variant A minus control",
        "",
        "| Segment | n A | n control | Success A | Success control | Uplift | Newcombe 95% CI | Raw p | Holm p |",
        "| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |",
    ]
    for row in report["segments"]:
        lines.append(
            "| {seg} | {na} | {nc} | {ra} | {rc} | {up} | {ci} | {raw} | {holm} |".format(
                seg=SEGMENT_LABELS[row["segment"]],
                na=integer(row["n_treatment"]),
                nc=integer(row["n_reference"]),
                ra=pct(row["rate_treatment"]),
                rc=pct(row["rate_reference"]),
                up=pp(row["risk_difference"]),
                ci=pp_span(*row["newcombe_ci"]),
                raw=format_p(row["chi2_p"]),
                holm=format_p(row["holm_p"]),
            )
        )

    lines += [
        "",
        "## Device estimates, Variant A minus control (exploratory)",
        "",
        "| Device | n A | n control | Uplift | Newcombe 95% CI | Raw p | Holm p |",
        "| --- | ---: | ---: | ---: | --- | ---: | ---: |",
    ]
    for row in report["devices"]:
        lines.append(
            "| {name} | {na} | {nc} | {up} | {ci} | {raw} | {holm} |".format(
                name=DEVICE_LABELS[row["device"]],
                na=integer(row["n_treatment"]),
                nc=integer(row["n_reference"]),
                up=pp(row["risk_difference"]),
                ci=pp_span(*row["newcombe_ci"]),
                raw=format_p(row["chi2_p"]),
                holm=format_p(row["holm_p"]),
            )
        )

    lines += [
        "",
        "## Absolute task success by segment and variant",
        "",
        "| Segment | Control | Variant A | Variant B |",
        "| --- | --- | --- | --- |",
    ]
    for segment in SEGMENT_ORDER:
        cells = {
            cell["variant"]: cell
            for cell in report["cells"]
            if cell["segment"] == segment
        }
        bits = []
        for variant in VARIANT_ORDER:
            cell = cells[variant]
            bits.append(f"{pct(cell['success_rate'])} (n={integer(cell['n'])})")
        lines.append(f"| {SEGMENT_LABELS[segment]} | " + " | ".join(bits) + " |")

    lines += [
        "",
        "## Median task time by segment and variant",
        "",
        "Seconds. These medians are descriptive. The pre-registered time test is the overall Mann-Whitney test, not a test inside each segment.",
        "",
        "| Segment | Control | Variant A | Variant B |",
        "| --- | ---: | ---: | ---: |",
    ]
    for row in report["median_time_by_segment"]:
        lines.append(
            "| {seg} | {c} s | {a} s | {b} s |".format(
                seg=SEGMENT_LABELS[row["segment"]],
                c=num(row["control"], 2),
                a=num(row["variant_a"], 2),
                b=num(row["variant_b"], 2),
            )
        )

    assign = report["assignment"]
    lines += ["", "## Assignment", ""]
    for arm in assign["arms"]:
        lines.append(
            f"- {VARIANT_LABELS[arm['variant']]}: n={integer(arm['n'])}, "
            f"share {pct(arm['share'])}, expected {pct(arm['expected_share'])}, "
            f"deviation {arm['deviation_pp']:+.2f} pp."
        )
    alarm = "fired" if assign["alarm"] else "did not fire"
    lines.append(
        f"- Sample-ratio chi-square {num(assign['chi2'], 2)}, p = {format_p(assign['p'])}. "
        f"The p < {assign['alarm_p_threshold']:.3f} alarm {alarm}."
    )
    lines.append(
        f"- Variant by segment balance: chi-square {num(assign['segment_balance']['chi2'], 2)} "
        f"on {assign['segment_balance']['df']} df, p = {format_p(assign['segment_balance']['p'])}."
    )
    lines.append(
        f"- Variant by device balance: chi-square {num(assign['device_balance']['chi2'], 2)} "
        f"on {assign['device_balance']['df']} df, p = {format_p(assign['device_balance']['p'])}."
    )

    cal = report["calibration"]
    lines += ["", "## Simulator calibration", ""]
    lines.append(
        f"- Linear predictors clipped at the probability bounds: {cal['n_clipped_linear_predictor']}."
    )
    lines.append(
        f"- Overall mean success probability {pct(cal['overall_expected'])}; "
        f"observed success {pct(cal['overall_observed'])}."
    )
    for variant in VARIANT_ORDER:
        row = cal["by_variant"][variant]
        lines.append(
            f"- {VARIANT_LABELS[variant]}: expected {pct(row['expected'])}, observed {pct(row['observed'])}."
        )

    power = report["power"]
    lines += [
        "",
        "## Power at the pre-registered 5-point effect",
        "",
        (
            f"- Unpooled normal sample size {num(power['n_unpooled_normal'], 2)} "
            f"per group ({integer(power['n_unpooled_normal_ceil'])} rounded up)."
        ),
        (
            f"- statsmodels Cohen's h {num(power['cohens_h'], 4)} gives "
            f"{num(power['n_statsmodels_cohens_h'], 2)} "
            f"({integer(power['n_statsmodels_cohens_h_ceil'])} rounded up)."
        ),
        (
            f"- Starter shortcut, recomputed: {num(power['n_starter_fallback_control_variance'], 2)} "
            f"using z = 1.96 and 0.84 with the control variance only. "
            f"Nearest integer {integer(power['n_starter_fallback_nearest'])} "
            f"(the constant the starter wrote when statsmodels was missing). "
            f"Ceiling {integer(power['n_starter_fallback_ceil'])}."
        ),
        (
            f"- Power for a 5-point lift from 0.52 at the realized "
            f"n of {integer(power['realized_n_variant_a'])} and {integer(power['realized_n_control'])}: "
            f"{pct(power['achieved_power_for_5pp_at_realized_n'])}."
        ),
        (
            f"- Minimum detectable lift at 80% power with those arm sizes: "
            f"{pp(power['mde_at_80_power_realized_n'])}."
        ),
        "",
        "## Sequential replay",
        "",
        "| Information | Realized fraction | n A | n control | z | Boundary | Nominal alpha | p | Crosses boundary | Naive p < 0.05 |",
        "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |",
    ]
    for look in report["sequential"]["looks"]:
        lines.append(
            "| {info:.2f} | {real:.4f} | {na} | {nc} | {z:.2f} | {bound:.2f} | {nom} | {p} | {cross} | {naive} |".format(
                info=look["information_fraction"],
                real=look["realized_fraction"],
                na=integer(look["n_a"]),
                nc=integer(look["n_c"]),
                z=look["z"],
                bound=look["z_boundary"],
                nom=format_p(look["nominal_alpha"]),
                p=format_p(look["p"]),
                cross="yes" if look["crosses_boundary"] else "no",
                naive="yes" if look["naive_p_lt_05"] else "no",
            )
        )
    stopped = (
        "An interim look crossed the O'Brien-Fleming boundary."
        if report["sequential"]["would_have_stopped_early"]
        else "No interim look crossed the O'Brien-Fleming boundary."
    )
    naive = (
        "A naive p < 0.05 rule would have stopped at an interim look."
        if report["sequential"]["naive_rule_would_have_stopped_early"]
        else "A naive p < 0.05 rule would not have stopped at an interim look."
    )
    lines += ["", stopped, "", naive, ""]

    logit = report["logistic_sensitivity"]
    or_a = _param(logit, "variant_a", interaction=False)
    or_b = _param(logit, "variant_b", interaction=False)
    lines += [
        "## Logistic sensitivity",
        "",
        (
            f"- Variant A odds ratio {num(or_a['odds_ratio'], 2)} "
            f"(p = {format_p(or_a['p'])}), adjusted for segment, device, and pre-engagement."
        ),
        (
            f"- Variant B odds ratio {num(or_b['odds_ratio'], 2)} "
            f"(p = {format_p(or_b['p'])}) in the same model."
        ),
        (
            f"- Variant-by-segment interaction likelihood-ratio chi-square "
            f"{num(logit['interaction_lr'], 2)} on {logit['interaction_df']} df, "
            f"p = {format_p(logit['interaction_p'])}."
        ),
        "",
        "## Decision",
        "",
    ]
    decision = report["decision"]
    lines.append("Ship Variant A." if decision["ship_variant_a"] else "Do not ship Variant A.")
    lines.append("")
    five = decision["hypothesis_at_least_5pp_confirmed"]
    lines.append(
        "The claim of at least 5 percentage points is supported."
        if five
        else "The claim of at least 5 percentage points is not supported."
    )
    lines.append("")
    lines.append(
        "Primary interval lower bound is above 0."
        if decision["primary_ci_lower_bound_above_0"]
        else "Primary interval lower bound is not above 0."
    )
    lines.append("")
    lines.append(
        "Guardrails are clear." if decision["guardrails_clear"] else "A guardrail is breached."
    )
    lines.append("")
    lines.append(
        "Assistive-tech uplift is non-negative."
        if decision["assistive_tech_uplift_nonnegative"]
        else "Assistive-tech uplift is negative."
    )
    lines.append("")
    if decision["any_segment_point_estimate_negative"]:
        lines.append("At least one segment point estimate is negative.")
    else:
        lines.append("No segment point estimate is negative.")
    lines.append("")
    if decision["any_segment_significant_harm_holm"]:
        lines.append("At least one segment shows Holm-significant harm.")
    else:
        lines.append("No segment shows Holm-significant harm.")
    lines.append("")
    guards = decision["guardrails"]
    lines.append(
        "- Guardrail one-sided p, more errors on Variant A: "
        f"{format_p(guards['errors']['one_sided_p_variant_a_worse'])}."
    )
    lines.append(
        "- Guardrail one-sided p, slower on Variant A: "
        f"{format_p(guards['time']['one_sided_p_variant_a_worse'])}."
    )
    lines.append(
        "- Guardrail one-sided p, lower SUS on Variant A: "
        f"{format_p(guards['sus']['one_sided_p_variant_a_worse'])}."
    )
    lines.append("")
    return "\n".join(lines)


def _style():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titlesize": 13,
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.grid": True,
            "grid.color": "#e5e7eb",
            "grid.linewidth": 0.8,
            "axes.axisbelow": True,
        }
    )


def _save(fig: plt.Figure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def _success_axis(ax, report: dict) -> None:
    summary = report["summary"]
    xs = np.arange(len(VARIANT_ORDER))
    rates = np.array([summary[v]["success_rate"] * 100 for v in VARIANT_ORDER])
    low = np.array([summary[v]["wilson_ci"][0] * 100 for v in VARIANT_ORDER])
    high = np.array([summary[v]["wilson_ci"][1] * 100 for v in VARIANT_ORDER])
    for i, variant in enumerate(VARIANT_ORDER):
        ax.errorbar(
            xs[i],
            rates[i],
            yerr=[[rates[i] - low[i]], [high[i] - rates[i]]],
            fmt="o",
            color=COLORS[variant],
            ecolor="#1f2937",
            elinewidth=1.4,
            capsize=4,
            markersize=9,
        )
        ax.text(xs[i], high[i] + 0.6, f"{rates[i]:.2f}%", ha="center", va="bottom", fontsize=9)
    ax.set_xticks(
        xs,
        [f"{VARIANT_LABELS[v]}\nn = {summary[v]['n']:,}" for v in VARIANT_ORDER],
    )
    ax.set_ylabel("Task success (%)")
    ax.set_xlabel("Wilson 95% interval. Axis does not start at 0. Synthetic study.")
    ax.set_title("Task success by variant")
    pad = 4
    ax.set_ylim(min(low) - pad, max(high) + pad)
    ax.set_xlim(-0.5, len(VARIANT_ORDER) - 0.5)
    ax.grid(axis="x", visible=False)


def _uplift_axis(
    ax,
    rows: list[dict],
    label_key: str,
    labels: dict[str, str],
    title: str,
    show_legend: bool = True,
) -> None:
    rows = list(rows)
    y = np.arange(len(rows))
    est = np.array([row["risk_difference"] * 100 for row in rows])
    low = np.array([row["newcombe_ci"][0] * 100 for row in rows])
    high = np.array([row["newcombe_ci"][1] * 100 for row in rows])
    ax.errorbar(
        est,
        y,
        xerr=[est - low, high - est],
        fmt="o",
        color="#0072B2",
        ecolor="#1f2937",
        elinewidth=1.4,
        capsize=3,
        markersize=7,
    )
    ax.axvline(0, color="#111827", lw=1, label="No difference")
    ax.axvline(5, color="#9B2226", lw=1, ls="--", label="5 pp hypothesis")
    ax.set_yticks(
        y,
        [
            f"{labels[row[label_key]]}   A {row['n_treatment']:,} / C {row['n_reference']:,}"
            for row in rows
        ],
    )
    ax.invert_yaxis()
    span = max(float(high.max() - low.min()), 5.0)
    pad = 0.12 * span
    label_gap = max(1.2, 0.04 * span)
    ax.set_xlim(min(0.0, float(low.min())) - pad, float(high.max()) + label_gap + 7.5)
    for yi, estimate, right in zip(y, est, high):
        ax.text(right + label_gap, yi, f"{estimate:+.2f} pp", va="center", ha="left", fontsize=8, color="#111827")
    ax.set_xlabel("Variant A minus control, percentage points (Newcombe 95% CI)")
    ax.set_title(title)
    if show_legend:
        ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
    ax.grid(axis="y", visible=False)


def _secondary_figure(report: dict) -> plt.Figure:
    summary = report["summary"]
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.4))
    xs = np.arange(len(VARIANT_ORDER))
    labels = [VARIANT_LABELS[v] for v in VARIANT_ORDER]

    ax = axes[0, 0]
    times = [summary[v]["median_time_s"] for v in VARIANT_ORDER]
    ax.bar(xs, times, color=[COLORS[v] for v in VARIANT_ORDER], width=0.62)
    for i, value in enumerate(times):
        ax.text(xs[i], value + 2.2, f"{value:.2f}", ha="center", fontsize=8)
    ax.set_xticks(xs, labels)
    ax.set_ylim(0, max(times) * 1.22)
    ax.set_ylabel("Seconds")
    ax.set_title("Median task time")
    ax.grid(axis="x", visible=False)

    ax = axes[0, 1]
    for i, variant in enumerate(VARIANT_ORDER):
        value = summary[variant]["mean_errors"]
        low, high = summary[variant]["errors_ci"]
        ax.errorbar(
            xs[i], value, yerr=[[value - low], [high - value]],
            fmt="o", color=COLORS[variant], ecolor="#1f2937", capsize=3, markersize=8,
        )
        ax.text(xs[i], high + 0.08, f"{value:.3f}", ha="center", fontsize=8)
    ax.set_xticks(xs, labels)
    ax.set_ylim(0, 2.4)
    ax.set_ylabel("Errors per participant")
    ax.set_title("Mean errors")
    ax.grid(axis="x", visible=False)

    ax = axes[1, 0]
    for i, variant in enumerate(VARIANT_ORDER):
        value = summary[variant]["sus_mean"]
        low, high = summary[variant]["sus_ci"]
        ax.errorbar(
            xs[i], value, yerr=[[value - low], [high - value]],
            fmt="o", color=COLORS[variant], ecolor="#1f2937", capsize=3, markersize=8,
        )
        ax.text(xs[i], high + 2.0, f"{value:.2f}", ha="center", fontsize=8)
    ax.axhline(SUS_EXTERNAL_BENCHMARK, color="#9B2226", ls="--", lw=1)
    ax.text(1.0, 90, "Dashed line: external average 68", color="#9B2226", fontsize=8, ha="center")
    ax.set_xticks(xs, labels)
    ax.set_ylim(0, 100)
    ax.set_ylabel("SUS (0–100)")
    ax.set_title("Mean SUS")
    ax.grid(axis="x", visible=False)

    ax = axes[1, 1]
    for i, variant in enumerate(VARIANT_ORDER):
        value = summary[variant]["seq_mean"]
        low, high = summary[variant]["seq_ci"]
        ax.errorbar(
            xs[i], value, yerr=[[value - low], [high - value]],
            fmt="o", color=COLORS[variant], ecolor="#1f2937", capsize=3, markersize=8,
        )
        ax.text(xs[i], high + 0.18, f"{value:.2f}", ha="center", fontsize=8)
    ax.set_xticks(xs, labels)
    ax.set_ylim(1, 7)
    ax.set_ylabel("SEQ (1–7)")
    ax.set_title("Mean SEQ")
    ax.grid(axis="x", visible=False)

    fig.suptitle("Secondary metrics by variant", fontsize=14)
    fig.tight_layout()
    return fig


def _sequential_axis(ax, report: dict, show_legend: bool = True) -> None:
    path = report["sequential"]["path"]
    looks = report["sequential"]["looks"]
    ax.plot(
        [point["information_fraction"] for point in path],
        [point["z"] for point in path],
        color="#0072B2",
        lw=1.8,
        label="Observed z",
    )
    ax.plot(
        [look["information_fraction"] for look in looks],
        [look["z_boundary"] for look in looks],
        "o--",
        color="#111827",
        lw=1.2,
        label="OF spending boundary",
    )
    ax.plot(
        [look["information_fraction"] for look in looks],
        [-look["z_boundary"] for look in looks],
        "o--",
        color="#111827",
        lw=1.2,
    )
    ax.axhline(report["naive_two_sided_critical_z"], color="#6b7280", ls=":", lw=1.2, label="Naive two-sided 5%")
    ax.axhline(-report["naive_two_sided_critical_z"], color="#6b7280", ls=":", lw=1.2)
    ax.scatter(
        [look["information_fraction"] for look in looks],
        [look["z"] for look in looks],
        s=36,
        color="#0072B2",
        zorder=3,
    )
    ax.axhline(0, color="#e5e7eb", lw=1)
    ax.set_xlabel("Information fraction for Variant A versus control")
    ax.set_ylabel("z statistic")
    ax.set_title("Sequential replay of the primary contrast")
    ax.set_xlim(0, 1.05)
    if show_legend:
        ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3)
    ax.grid(axis="x", visible=False)


def make_charts(report: dict) -> None:
    _style()
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    _success_axis(ax, report)
    _save(fig, CHART_DIR / "task_success.png")

    fig = _secondary_figure(report)
    _save(fig, CHART_DIR / "secondary_metrics.png")

    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    _uplift_axis(ax, report["segments"], "segment", SEGMENT_LABELS, "Segment uplift for Variant A")
    _save(fig, CHART_DIR / "segment_uplift.png")

    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    _uplift_axis(ax, report["devices"], "device", DEVICE_LABELS, "Device uplift for Variant A (exploratory)")
    _save(fig, CHART_DIR / "device_uplift.png")

    fig, ax = plt.subplots(figsize=(8.4, 5.2))
    _sequential_axis(ax, report)
    _save(fig, CHART_DIR / "sequential_path.png")

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.6))
    _success_axis(axes[0, 0], report)
    _uplift_axis(
        axes[0, 1], report["segments"], "segment", SEGMENT_LABELS,
        "Segment uplift for Variant A", show_legend=False,
    )
    _sequential_axis(axes[1, 0], report, show_legend=False)
    # SUS-only panel on the overview, so the fourth cell is not a repeat of the full secondary figure.
    summary = report["summary"]
    ax = axes[1, 1]
    xs = np.arange(len(VARIANT_ORDER))
    values = [summary[v]["sus_mean"] for v in VARIANT_ORDER]
    for i, variant in enumerate(VARIANT_ORDER):
        low, high = summary[variant]["sus_ci"]
        ax.errorbar(
            xs[i],
            values[i],
            yerr=[[values[i] - low], [high - values[i]]],
            fmt="o",
            color=COLORS[variant],
            ecolor="#1f2937",
            capsize=3,
            markersize=8,
        )
        ax.text(xs[i], high + 2.5, f"{values[i]:.2f}", ha="center", fontsize=8)
    ax.axhline(SUS_EXTERNAL_BENCHMARK, color="#9B2226", ls="--", lw=1)
    ax.text(1.0, 88, "Dashed line: external average 68", color="#9B2226", fontsize=8, ha="center")
    ax.set_xticks(xs, [VARIANT_LABELS[v] for v in VARIANT_ORDER])
    ax.set_ylim(0, 100)
    ax.set_title("Mean SUS")
    ax.set_ylabel("SUS (0–100)")
    ax.grid(axis="x", visible=False)
    fig.suptitle("Synthetic UX experiment overview", fontsize=14)
    fig.tight_layout()
    _save(fig, OUTPUT_DIR / "charts.png")


def main() -> None:
    frame, draw = simulate()
    report = build_report(frame, draw)
    DATA_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    frame.to_csv(DATA_PATH, index=False)
    (OUTPUT_DIR / "metrics.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    figures = render_key_figures(report)
    (OUTPUT_DIR / "key_figures.md").write_text(figures)
    make_charts(report)
    decision = report["decision"]
    print(
        "Ship Variant A."
        if decision["ship_variant_a"]
        else "Do not ship Variant A."
    )
    print(
        "The claim of at least 5 percentage points is supported."
        if decision["hypothesis_at_least_5pp_confirmed"]
        else "The claim of at least 5 percentage points is not supported."
    )
    print(f"Wrote {DATA_PATH.relative_to(ROOT)}, {OUTPUT_DIR.relative_to(ROOT)}/, and {CHART_DIR.relative_to(ROOT)}/")


if __name__ == "__main__":
    main()

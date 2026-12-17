"""Checks that the seeded study, the report, and the write-up stay tied together."""

import json
import math
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from statsmodels.stats.proportion import proportion_confint

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import analysis


@pytest.fixture(scope="module")
def simulated():
    frame, draw = analysis.simulate()
    report = analysis.build_report(frame, draw)
    return frame, draw, report


def test_simulator_matches_the_shipped_study(simulated):
    frame, _, _ = simulated
    shipped = pd.read_csv(ROOT / "data" / "experiment.csv")
    pd.testing.assert_frame_equal(
        frame.reset_index(drop=True),
        shipped,
        check_dtype=False,
        rtol=0,
        atol=0,
    )
    assert list(frame.variant).count("control") == 1242
    assert list(frame.variant).count("variant_a") == 1164
    assert list(frame.variant).count("variant_b") == 1194
    first = frame.iloc[0]
    assert first.participant_id == "SYN-0000"
    assert first.variant == "variant_b"
    assert first.segment == "new"
    assert first.device == "mobile"
    assert first.pre_engagement == -0.952
    assert first.task_success == 0
    assert first.time_s == 84.5
    assert first.errors == 2
    assert first.sus == 73.5
    assert first.seq == 4.7
    assert bool(frame.synthetic.all())


def test_wilson_matches_statsmodels():
    low, high = analysis.wilson_interval(622, 1242)
    ref = proportion_confint(622, 1242, alpha=0.05, method="wilson")
    assert low == pytest.approx(ref[0], abs=1e-10)
    assert high == pytest.approx(ref[1], abs=1e-10)


def test_holm_stepdown():
    adjusted = analysis.holm({"a": 0.01, "b": 0.04, "c": 0.03, "d": 0.20})
    assert adjusted["a"] == pytest.approx(0.04)
    assert adjusted["c"] == pytest.approx(0.09)
    assert adjusted["b"] == pytest.approx(0.09)
    assert adjusted["d"] == pytest.approx(0.20)


def test_power_formulas_are_computed():
    n = analysis.n_per_group_unpooled(0.57, 0.52)
    assert math.ceil(n) == 1554
    coarse = (1.96 + 0.84) ** 2 * 2 * 0.52 * 0.48 / 0.05**2
    assert round(coarse) == 1565
    assert math.ceil(coarse) == 1566


def test_report_matches_committed_metrics(simulated):
    _, _, report = simulated
    on_disk = json.loads((ROOT / "outputs" / "metrics.json").read_text())
    assert json.loads(json.dumps(report)) == on_disk


def test_key_figures_match_the_report(simulated):
    _, _, report = simulated
    rendered = analysis.render_key_figures(report).strip()
    assert rendered == (ROOT / "outputs" / "key_figures.md").read_text().strip()


def test_decision_follows_the_interval(simulated):
    _, _, report = simulated
    primary = report["contrasts"]["variant_a_vs_control"]
    low = primary["newcombe_ci"][0]
    decision = report["decision"]
    assert decision["ship_variant_a"] is True
    assert decision["hypothesis_at_least_5pp_confirmed"] is False
    assert low > 0
    assert low < 0.05
    assert decision["guardrails_clear"] is True
    assert decision["any_segment_point_estimate_negative"] is False
    text = (ROOT / "outputs" / "key_figures.md").read_text()
    assert "Ship Variant A." in text
    assert "The claim of at least 5 percentage points is not supported." in text


def test_charts_are_pngs():
    for name in (
        "task_success.png",
        "secondary_metrics.png",
        "segment_uplift.png",
        "device_uplift.png",
        "sequential_path.png",
    ):
        path = ROOT / "charts" / name
        blob = path.read_bytes()
        assert blob.startswith(b"\x89PNG"), name
        assert len(blob) > 10_000, name
    overview = (ROOT / "outputs" / "charts.png").read_bytes()
    assert overview.startswith(b"\x89PNG")
    assert len(overview) > 10_000


def test_script_runs_from_another_directory():
    completed = subprocess.run(
        [sys.executable, str(ROOT / "analysis.py")],
        cwd="/tmp",
        check=False,
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert completed.returncode == 0, completed.stderr
    assert "Ship Variant A." in completed.stdout
    assert "not supported" in completed.stdout


def test_readme_embeds_the_executed_figures_only():
    figures = (ROOT / "outputs" / "key_figures.md").read_text().strip()
    readme = (ROOT / "README.md").read_text()
    assert figures in readme
    import re

    tokens = re.findall(
        r"\d{1,3}(?:,\d{3})+(?:\.\d+)?%?|\d+\.\d+(?:e[+-]\d+)?%?|\d+%?",
        readme,
        flags=re.I,
    )
    missing = sorted({token for token in tokens if token not in figures})
    assert missing == []

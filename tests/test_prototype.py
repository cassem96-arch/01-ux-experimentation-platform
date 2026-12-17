"""Static checks for the Variant A prototype. Interaction is covered in the browser."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HTML = (ROOT / "prototype" / "index.html").read_text()


def test_accessibility_hooks_are_present():
    required = [
        'lang="en"',
        'href="#task"',
        "min-height: 44px",
        "min-width: 44px",
        ":focus-visible",
        "prefers-reduced-motion",
        'role="progressbar"',
        'role="alert"',
        'role="status"',
        'aria-valuetext',
        'autocomplete="given-name"',
        "Skip for now",
        "Choose one goal to continue",
        "nothing was saved or sent",
    ]
    missing = [item for item in required if item not in HTML]
    assert missing == []


def test_prototype_does_not_hardcode_study_results():
    for banned in ("14.64", "58.16%", "50.08%", "chi-square", "Newcombe"):
        assert banned not in HTML

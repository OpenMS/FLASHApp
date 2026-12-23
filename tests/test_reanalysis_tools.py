"""Latency budgets and the summary-video plan of tools/reanalysis (no browser)."""

import sys
from pathlib import Path

import pytest

pytest.importorskip("yaml")
pytest.importorskip("PIL")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "reanalysis"))

import cut  # noqa: E402
import report  # noqa: E402

TABLE = {"default": 1.0, "View: *": 1.0, "choose experiment: *": 1.5, "* row *": 0.5}


def test_most_specific_budget_wins():
    assert report.budget_for("View: Native", TABLE) == 1.0
    assert report.budget_for("choose experiment: TMT", TABLE) == 1.5
    assert report.budget_for("Proteoforms: row 2", TABLE) == 0.5
    assert report.budget_for("Run analysis", TABLE) == 1.0


def test_scenario_budgets_load():
    table = report.budgets()
    assert table["default"] > 0
    assert cut.scenario_spec("explore-examples")["steps"]


def test_summary_flags_actions_over_budget():
    runs = [{"scenario": "s", "folder": "f", "failed": "", "actions": [
        {"label": "View: Identification", "latency": 3.0},
        {"label": "Proteoforms: row 2", "latency": 0.2}]}]
    summary = report.summarise(runs, TABLE)
    assert [o["label"] for o in summary["over_budget"]] == ["View: Identification"]
    assert "1 of 2 actions over budget" in report.markdown(summary)


def test_plan_keeps_clicks_real_time_and_speeds_up_waits():
    events = [
        {"kind": "chapter", "label": "Run analysis", "start": 0.0, "end": 0.0, "latency": 0},
        {"kind": "wait", "label": "Run", "start": 1.0, "end": 601.0, "latency": 0},
        {"kind": "action", "label": "View: Native", "start": 605.0, "end": 608.0,
         "latency": 2.0},
    ]
    segs = cut.plan(events, 610.0, TABLE, "t", "")
    wait = next(s for s in segs if s.kind == "wait")
    action = next(s for s in segs if s.kind == "action")
    assert wait.length == pytest.approx(cut.WAIT_TARGET)
    assert action.speed == 1 and action.src_start <= 605.0
    assert action.latency > action.budget
    assert segs[0].kind == "card" and segs[1].card[0] == "Run analysis"


def _record():
    pytest.importorskip("playwright")
    import record  # noqa: E402
    return record


def test_file_patterns_match_one_or_several():
    record = _record()
    assert record.matches("Mix_bLacLys_MS1.raw", "Mix_bLacLys_*.raw")
    assert record.matches("BSA_highres_MS1.raw", ["Mix_bLacBSA_*.raw", "BSA_highres_MS1.raw"])
    assert not record.matches("Lysozyme_MS1.raw", "Mix_*.raw")
    assert record.matches("anything.raw", None)


def test_every_step_has_an_action_and_every_scenario_its_sources():
    record = _record()
    import yaml
    spec = yaml.safe_load((Path(cut.__file__).parent / "scenarios.yaml").read_text())
    for name, scenario in spec["scenarios"].items():
        for step in scenario["steps"]:
            (kind,) = step
            assert hasattr(record.Session, f"do_{kind}"), (name, kind)
        if name != "explore-examples":
            assert scenario.get("sources"), name
            assert "needs" not in scenario, name

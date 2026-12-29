"""Latency report over one or more recorded scenarios.

    python tools/reanalysis/report.py reanalysis-out [--json report.json] [--strict]

Reads ``<out>/<scenario>/latency.json`` written by ``record.py`` and prints, per
action, how long the user waited (from the click until the page and every
visible chart had stopped changing) against the budget in ``scenarios.yaml``.
Actions recorded in several scenarios or runs are folded into median and p95.
``--strict`` exits 1 when an action is over its budget or a scenario failed, so
the routine run can gate on it.
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import re
import statistics
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent


def budgets(path: Path = Path(HERE, "scenarios.yaml")) -> dict:
    return (yaml.safe_load(path.read_text()) or {}).get("budgets", {"default": 1.0})


def budget_for(label: str, table: dict) -> float:
    """The budget of the most specific pattern that matches ``label``."""
    best, size = table.get("default", 1.0), -1
    for pattern, seconds in table.items():
        if pattern == "default":
            continue
        if fnmatch.fnmatchcase(label, pattern) and len(pattern) > size:
            best, size = float(seconds), len(pattern)
    return float(best)


def kind_of(label: str) -> str:
    """Group labels by what the user did, so runs of other data fold together."""
    if label.startswith("View: "):
        return label
    if label.startswith("choose experiment: "):
        return "Switch experiment"
    if re.search(r": row \d+$", label):
        return "Pick a table row"
    if label.startswith("Open "):
        return label
    return label


def load(out: Path) -> list[dict]:
    runs = []
    for f in sorted(out.glob("*/latency.json")) + sorted(out.glob("*/*/latency.json")):
        data = json.loads(f.read_text())
        data["folder"] = str(f.parent)
        runs.append(data)
    return runs


def p95(values: list[float]) -> float:
    if len(values) == 1:
        return values[0]
    ordered = sorted(values)
    return ordered[min(len(ordered) - 1, round(0.95 * (len(ordered) - 1)))]


def summarise(runs: list[dict], table: dict) -> dict:
    groups: dict[str, list[float]] = {}
    example: dict[str, str] = {}
    over = []
    for run in runs:
        for a in run["actions"]:
            groups.setdefault(kind_of(a["label"]), []).append(a["latency"])
            example.setdefault(kind_of(a["label"]), a["label"])
            limit = budget_for(a["label"], table)
            if a["latency"] > limit:
                over.append({"scenario": run["scenario"], "label": a["label"],
                             "latency": a["latency"], "budget": limit,
                             "shot": a.get("shot", ""), "folder": run["folder"]})
    rows = []
    for name, values in groups.items():
        rows.append({"action": name, "n": len(values),
                     "median": round(statistics.median(values), 2),
                     "p95": round(p95(values), 2), "max": round(max(values), 2),
                     "budget": budget_for(example[name], table)})
    rows.sort(key=lambda r: -r["p95"])
    failed = [{"scenario": r["scenario"], "error": r["failed"]} for r in runs if r.get("failed")]
    return {"actions": rows, "over_budget": over, "failed": failed,
            "scenarios": [r["scenario"] for r in runs]}


def markdown(summary: dict) -> str:
    lines = ["| Action | n | median s | p95 s | max s | budget s |",
             "|---|---:|---:|---:|---:|---:|"]
    for r in summary["actions"]:
        flag = " ⚠" if r["p95"] > r["budget"] else ""
        lines.append(f"| {r['action']}{flag} | {r['n']} | {r['median']:.2f} | "
                     f"{r['p95']:.2f} | {r['max']:.2f} | {r['budget']:.1f} |")
    text = "\n".join(lines)
    over = summary["over_budget"]
    text += f"\n\n{len(over)} of {sum(r['n'] for r in summary['actions'])} actions over budget."
    for f in summary["failed"]:
        text += f"\n\nFAILED {f['scenario']}: {f['error']}"
    return text


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--json", type=Path, help="also write the summary as JSON")
    ap.add_argument("--strict", action="store_true",
                    help="exit 1 when an action is over budget or a scenario failed")
    a = ap.parse_args()
    summary = summarise(load(a.out), budgets())
    print(markdown(summary))
    if a.json:
        a.json.write_text(json.dumps(summary, indent=1))
    if a.strict and (summary["over_budget"] or summary["failed"]):
        sys.exit(1)


if __name__ == "__main__":
    main()

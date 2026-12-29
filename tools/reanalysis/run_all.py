"""Record every scenario in parallel, cut the summary videos and write the report.

    python tools/reanalysis/run_all.py --url https://flashapp-reanalysis.webapps.openms.de
    python tools/reanalysis/run_all.py --only explore-examples --repeat 3 --strict

Each scenario runs in its own process and its own workspace
(``reanalysis-<scenario>``, or the one the scenario names), so the analyses run
side by side on the instance's workers. Afterwards every recorded folder is cut
into ``summary.mp4`` and ``report.md`` / ``report.json`` are written to
``--out``. ``--strict`` exits 1 when a scenario failed or an action is over its
budget: the routine run (CI or a schedule) gates on it.
"""

from __future__ import annotations

import argparse
import fnmatch
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cut import cut  # noqa: E402
from report import budgets, load, markdown, summarise  # noqa: E402


def scenarios(only: list[str], workflows: list[str]) -> list[str]:
    spec = yaml.safe_load(Path(HERE, "scenarios.yaml").read_text())["scenarios"]
    names = []
    for name, s in spec.items():
        if only and not any(fnmatch.fnmatchcase(name, o) for o in only):
            continue
        if workflows and s.get("workflow") not in workflows:
            continue
        names.append(name)
    return names


def record(name: str, url: str, out: Path, headed: bool) -> int:
    cmd = [sys.executable, str(Path(HERE, "record.py")), name, "--url", url,
           "--out", str(out)]
    if headed:
        cmd.append("--headed")
    log = Path(out, f"{name}.log")
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as f:
        code = subprocess.call(cmd, stdout=f, stderr=subprocess.STDOUT)
    lines = log.read_text().strip().splitlines()
    print(lines[-1] if lines else f"{name}: exit {code}")
    return code


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--url", default="http://localhost:8501")
    ap.add_argument("--out", type=Path, default=Path("reanalysis-out"))
    ap.add_argument("--only", nargs="*", default=[], help="scenario names or patterns")
    ap.add_argument("--workflow", nargs="*", default=[],
                    help="identification, tmt, lfq, native, viewer")
    ap.add_argument("--parallel", type=int, default=8)
    ap.add_argument("--repeat", type=int, default=1,
                    help="record each scenario this many times (latency spread)")
    ap.add_argument("--no-video", action="store_true")
    ap.add_argument("--headed", action="store_true")
    ap.add_argument("--strict", action="store_true")
    a = ap.parse_args()

    names = scenarios(a.only, a.workflow)
    if not names:
        sys.exit("no scenario matches")
    jobs = [(n, a.out if a.repeat == 1 else Path(a.out, f"run-{i + 1}"))
            for i in range(a.repeat) for n in names]
    with ThreadPoolExecutor(a.parallel) as pool:
        list(pool.map(lambda j: record(j[0], a.url, j[1], a.headed), jobs))

    if not a.no_video:
        for name, out in jobs:
            folder = Path(out, name)
            if Path(folder, "frames", "frames.json").exists():
                cut(folder)

    summary = summarise(load(a.out), budgets())
    text = markdown(summary)
    Path(a.out, "report.md").write_text(f"# FLASHApp latency, {a.url}\n\n{text}\n")
    Path(a.out, "report.json").write_text(__import__("json").dumps(summary, indent=1))
    print(text)
    if a.strict and (summary["over_budget"] or summary["failed"]):
        sys.exit(1)


if __name__ == "__main__":
    main()

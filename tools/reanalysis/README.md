# Reanalysis recordings and the Viewer latency test

These scripts drive FLASHApp in a headless browser the way a user does. They
record each session, cut it into a short summary video and measure how long
every click keeps the user waiting.

They serve two purposes:

- **Reanalysis of PRIDE studies.** Each `PXD…` scenario imports one dataset from
  PRIDE, describes the experiment and runs it. It then sets up the views that
  reproduce what the linked paper reports. These run on the reanalysis instance
  (`k8s/overlays/reanalysis`, no captcha, many workers).
- **Routine latency test.** `explore-examples` needs only the example workspace.
  It opens the Viewer, switches views and experiments, and picks table rows. Run
  it on any instance, before a release or on a schedule.

| Script | What it does |
|---|---|
| `record.py <scenario>` | Plays one scenario. Writes `frames/` (screencast), `events.json`, `latency.json` and `shots/` to `<out>/<scenario>/`. |
| `cut.py <folder>` | Writes `summary.mp4`, with clicks at real speed and long waits fast-forwarded. |
| `report.py <out>` | Prints median and p95 per action against the budgets. `--strict` exits 1 when an action is over budget. |
| `run_all.py` | Records the selected scenarios in parallel, one workspace each, then cuts the videos and writes the latency report (Markdown and JSON) into the output folder. |

`cut.py` builds the summary video like this:

- a title card;
- one card per chapter;
- every click at real speed, with a stopwatch that stops once the page and
  every chart have settled (red when over budget);
- runs and imports fast-forwarded, with the elapsed time shown;
- a closing card listing the slowest actions.

## Running

```bash
pip install playwright pyyaml pillow     # Chromium and ffmpeg must be installed
python tools/reanalysis/run_all.py --only explore-examples --repeat 3 \
    --url https://flashapp-reanalysis.webapps.openms.de --out reanalysis-out --strict
python tools/reanalysis/run_all.py --workflow tmt lfq identification native \
    --url https://flashapp-reanalysis.webapps.openms.de --parallel 16
```

Set `CHROMIUM` to the browser binary if Playwright's own is not installed.

## How latency is measured

The clock starts at the click. It stops when, for 1.5 s:

- the page has stopped changing;
- Streamlit has finished its rerun;
- every component frame (the Insight charts and tables) has stopped drawing.

The reported latency is the time from the click until the last change. It is
what the user waits for, including charts that are still filling in.

`budgets` in `scenarios.yaml` sets how long each kind of action may take. The
goal is no perceptible wait in the Viewer.

## Writing a scenario

A scenario is a list of steps, each a one-key mapping. The step kinds are
described in `record.py`.

- `needs` lists what must be settled before a reanalysis scenario can run
  (database, groups, channels).
- `paper` says what the summary video should show.

Quote values that contain `: `.

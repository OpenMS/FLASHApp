"""Record one scenario of tools/reanalysis/scenarios.yaml against a FLASHApp instance.

    python tools/reanalysis/record.py explore-examples --url http://localhost:8501
    python tools/reanalysis/record.py PXD074730 --url https://flashapp-reanalysis.webapps.openms.de

Writes to ``<out>/<scenario>/``: ``frames/`` (the whole session as a screencast,
JPEG frames with their times in ``frames.json``), ``events.json``
(every step with its start, end and latency, in seconds from the start),
``latency.json`` (the timed actions only) and ``shots/`` (a screenshot after each
step). ``cut.py`` turns the folder into a summary video, ``report.py`` folds
many folders into one latency report.

A scenario is a list of steps, each a one-key mapping:

    chapter: Describe experiment          # a title card in the summary video
    open: /TopDownViewer                  # a page of the app (workspace added)
    menu: Explore results                 # a menu entry
    pride: {accession: PXD074730, files: "*.raw", limit: 6}
                                          # files: one pattern or a list of names/patterns
    database: {search: "559292", proteome: UP000002311, proteins: all}
                                          # a UniProt proteome as the Protein database
    tab: Samples and groups                         # a tab of the page
    channels: {"128": {sample: S1, condition: A}}   # the isobaric label table
    design: https://.../file.sdrf.tsv     # import an SDRF or design.tsv as the groups
    browse: MS data                       # open the Browse dialog of that field
    pick: [file names]                    # files of the MS data field
    checkbox: {label: Identify proteoforms, on: true}
    select: {label: Protein database, option: "human.fasta"}
    segment: Label-free                   # a segmented control of the page
    run: {name: run name, timeout: 21600} # Run analysis, then wait for the run
    experiment: label of a result         # the Viewer's experiment selector
    view: Identification                  # a view of the view bar
    row: {table: Proteoforms of the compared runs, n: 1}
    button: Edit comparison
    shot: what the screenshot shows       # a full-page screenshot
    pause: 2                              # seconds, for the viewer of the video
"""

from __future__ import annotations

import argparse
import os
import fnmatch
import json
import re
import sys
import time
from pathlib import Path

import urllib.request

import yaml
from playwright.sync_api import sync_playwright

sys.path.insert(0, str(Path(__file__).parent))
from browser import Driver, Event, Recording, Screencast  # noqa: E402

HERE = Path(__file__).parent
CHROMIUM = os.environ.get("CHROMIUM") or (
    "/opt/pw-browsers/chromium" if Path("/opt/pw-browsers/chromium").exists() else None)
SIZE = {"width": 1600, "height": 1000}


def load(name: str, path: Path = HERE / "scenarios.yaml") -> dict:
    scenarios = yaml.safe_load(path.read_text())["scenarios"]
    if name not in scenarios:
        raise SystemExit(f"no scenario {name!r}; known: {', '.join(scenarios)}")
    return scenarios[name]


def matches(name: str, pattern) -> bool:
    """Whether a file name is wanted: no pattern, one pattern, or a list of them."""
    if not pattern:
        return True
    patterns = [pattern] if isinstance(pattern, str) else list(pattern)
    return any(fnmatch.fnmatch(name, p) for p in patterns)


class Session:
    """Runs the steps of one scenario on a Driver."""

    def __init__(self, d: Driver, base: str, workspace: str):
        self.d, self.base, self.workspace = d, base.rstrip("/"), workspace

    def url(self, path: str) -> str:
        sep = "&" if "?" in path else "?"
        return f"{self.base}{path}{sep}workspace={self.workspace}"

    def text(self) -> str:
        return " ".join(f.evaluate("() => document.body ? document.body.innerText : ''")
                        for f in self.d.page.frames if not f.is_detached())

    # -- steps ---------------------------------------------------------
    def step(self, kind: str, arg) -> None:
        getattr(self, f"do_{kind}")(arg)

    def do_chapter(self, title):
        self.d.phase = title
        self.d.chapter(title)

    def do_open(self, path):
        self.d.open(self.url(path), label=f"Open {path}")

    def do_menu(self, title):
        self.d.menu(title)

    def do_view(self, name):
        self.d.view(name)

    def do_experiment(self, label):
        self.d.experiment(label)

    def do_row(self, arg):
        self.d.table_row(arg["table"], int(arg.get("n", 1)) - 1)

    def do_button(self, name):
        self.d.button(name)

    def do_segment(self, option):
        self.d.segment(option)

    def do_checkbox(self, arg):
        self.d.checkbox(arg["label"], bool(arg.get("on", True)))

    def do_select(self, arg):
        self.d.selectbox(arg["label"], arg["option"])

    def do_tab(self, name):
        """Open a tab of the page, such as a step of Describe experiment."""
        self.d.timed(f"Tab: {name}", lambda: self.d.page.get_by_role(
            "tab", name=re.compile(re.escape(name))).first.click())

    def do_shot(self, label):
        self.d.screenshot(label)

    def do_pause(self, seconds):
        time.sleep(float(seconds))

    def do_browse(self, field):
        """Open the Browse dialog beside a file field (MS data first, then the database)."""
        n = 1 if str(field).lower().startswith("protein") else 0
        self.d.timed(f"Browse {field}", lambda: self.d.page.get_by_role(
            "button", name="📂 Browse").nth(n).click())
        self.d.page.get_by_role("dialog").first.wait_for()

    def do_database(self, arg):
        """Download a UniProt proteome through the Browse dialog of the database."""
        page, d = self.d.page, self.d
        self.do_browse("Protein database")
        dialog = page.get_by_role("dialog").first
        d.timed("Tab: Import from UniProt proteome",
                lambda: dialog.get_by_role("tab", name=re.compile("UniProt")).click())
        d.timed(f"Search {arg['search']}", lambda: (
            dialog.get_by_placeholder(re.compile("taxonomy", re.I)).first.fill(str(arg["search"])),
            dialog.get_by_role("button", name="Search").click()), timeout=120)
        if arg.get("proteome"):
            def pick():
                dialog.get_by_label(re.compile("proteomes? found")).first.click()
                page.get_by_role("option", name=re.compile(arg["proteome"])).first.click()
            d.timed(f"Proteome {arg['proteome']}", pick)
        scope = "All proteins" if arg.get("proteins", "reviewed") == "all" else "Reviewed"
        d.timed(f"Proteins: {scope}", lambda: dialog.get_by_text(
            re.compile(rf"^{scope}")).first.click())
        d.timed("Download the proteome", lambda: dialog.get_by_role(
            "button", name=re.compile("Add to")).first.click(), timeout=900)
        d.screenshot(f"Database {arg.get('proteome', arg['search'])}")
        page.keyboard.press("Escape")

    def do_channels(self, rows):
        """Fill in the sample and condition of labels in the isobaric label table.

        The table is a grid drawn on a canvas, so each cell is clicked where it
        is drawn (rows of equal height below the header), then edited.
        """
        page, d = self.d.page, self.d
        grid = page.locator('[data-testid="stDataFrame"]').filter(
            has=page.locator("canvas")).first
        labels = grid.evaluate(
            "g => [...g.querySelectorAll('td')].map(c => c.innerText)") or []
        rows_shown = len(labels) // 3 + 1  # the header, then one row per label

        def select(c, r):
            grid.scroll_into_view_if_needed()
            box = grid.locator("canvas").first.bounding_box()  # a rerun may move the table
            row_h = box["height"] / rows_shown
            x = box["x"] + box["width"] * (0.5 if c == 1 else 0.85)  # Sample, Condition
            y = box["y"] + row_h * (r + 1.5)
            page.mouse.click(x, y)
            page.wait_for_timeout(300)

        # The first click into the grid only gives it the focus: spend it on a cell.
        grid.scroll_into_view_if_needed()
        box = grid.locator("canvas").first.bounding_box()
        page.mouse.click(box["x"] + box["width"] * 0.5, box["y"] + box["height"] / rows_shown * 1.5)
        page.wait_for_timeout(300)
        page.keyboard.press("Escape")
        page.wait_for_timeout(300)
        for label, values in rows.items():
            r = next((i for i, t in enumerate(labels[::3]) if t.strip() == str(label)), None)
            if r is None:
                raise RuntimeError(f"no label {label} in the label table")
            for c, field in ((1, "sample"), (2, "condition")):
                if field not in values:
                    continue
                def edit(r=r, c=c, text=str(values[field])):
                    select(c, r)
                    page.keyboard.press("Enter")
                    page.wait_for_timeout(300)
                    page.keyboard.press("Control+A")
                    page.keyboard.type(text)
                    page.wait_for_timeout(200)
                    page.keyboard.press("Enter")
                    page.wait_for_timeout(2500)  # the table is saved on a rerun
                d.timed(f"Label {label}: {field} {values[field]}", edit, shot=False)
        d.screenshot("Label table")

    def do_design(self, url):
        """Import an SDRF (or design.tsv) from a link as the samples and groups."""
        local = Path(self.d.shots.parent, Path(url).name)
        if not local.exists():
            urllib.request.urlretrieve(url, local)  # noqa: S310 (a PRIDE link of the scenario)
        upload = self.d.page.locator('[data-testid="stFileUploader"]').filter(
            has_text="Import a design").locator("input[type=file]").first
        self.d.timed(f"Import design {local.name}", lambda: upload.set_input_files(str(local)))
        self.d.screenshot("Samples and groups")

    def do_pick(self, names):
        box = self.d.page.get_by_label("MS data").first
        for name in names:
            self.d.timed(f"Pick {name}", lambda n=name: (
                box.click(), self.d.page.get_by_role("option", name=n).first.click()),
                shot=False)

    def do_pride(self, arg):
        """Import files of a PRIDE dataset through the Browse dialog."""
        page, d = self.d.page, self.d
        dialog = page.get_by_role("dialog").first
        if not dialog.is_visible():
            self.do_browse("MS data")
        d.timed("Tab: Import from PRIDE",
                lambda: dialog.get_by_role("tab", name=re.compile("PRIDE")).click())
        # The workspace is the scenario's own: an import it already ran (or is
        # running) is this dataset's, so a re-recording does not download again.
        page.wait_for_timeout(3000)
        shown = dialog.inner_text()
        if "Cancel import" in shown or "Import finished:" in shown:
            d.wait_for(f"Import {arg['accession']}",
                       lambda: "Import finished:" in dialog.inner_text(),
                       timeout=float(arg.get("timeout", 4 * 3600)), every=10)
            d.screenshot(f"Imported {arg['accession']}")
            self._close_dialog()
            self._select_imported(arg["accession"], arg.get("files", "*"))
            return
        field = dialog.get_by_role("textbox").first
        d.timed(f"Look up {arg['accession']}", lambda: (
            field.fill(arg["accession"]),
            dialog.get_by_role("button", name="Look up").click()), timeout=300)
        pattern, limit = arg.get("files"), arg.get("limit")
        if pattern or limit:
            self._choose_files(dialog, pattern, limit)
        d.timed("Start import", lambda: dialog.get_by_role(
            "button", name=re.compile(r"^Import \d+ file")).click())
        d.wait_for(f"Import {arg['accession']}",
                   lambda: re.search(r"\d+ file\(s\) imported", self.text()) is not None,
                   timeout=float(arg.get("timeout", 4 * 3600)), every=10)
        d.screenshot(f"Imported {arg['accession']}")
        self._close_dialog()
        self._select_imported(arg["accession"], arg.get("files", "*"))

    def _select_imported(self, accession: str, pattern="*"):
        """Pick the scenario's runs: the folder the import put them in, without
        the files of that dataset another scenario of this workspace needs."""
        page = self.d.page
        page.wait_for_timeout(1500)
        box = page.locator('[data-testid="stMultiSelect"]').filter(has_text="MS data").first
        tags = box.locator('[data-baseweb="tag"]')
        names = [t.inner_text().strip() for t in tags.all()]
        if not names or any(not matches(n, pattern) for n in names) or \
                "Select the MS data to analyse" in self.text():
            pill = page.get_by_role("button", name=re.compile(rf"{re.escape(accession)}\b")).first
            self.d.timed(f"Folder {accession}", lambda: pill.click())
        for _ in range(500):
            page.wait_for_timeout(800)
            other = [t for t in tags.all() if not matches(t.inner_text().strip(), pattern)]
            if not other:
                break
            other[0].locator('span[role="presentation"], svg').last.click()
        if not tags.count():
            raise ValueError(f"no imported file of {accession} matches {pattern}")

    def _close_dialog(self):
        """Close the Browse dialog, which stays open after an import."""
        page = self.d.page
        dialog = page.get_by_role("dialog").first
        if not dialog.is_visible():
            return
        page.keyboard.press("Escape")
        try:
            dialog.wait_for(state="hidden", timeout=5000)
        except Exception:
            dialog.get_by_role("button", name="Close").first.click()
            dialog.wait_for(state="hidden", timeout=10000)

    def _choose_files(self, dialog, pattern, limit):
        """Untick the rows of the file table that are not wanted."""
        found = []
        self.d.wait_for("File list", lambda: found.extend(
            f for f in self.d.page.frames if self._file_table(f)) or found,
            timeout=600, every=2)
        if not found:
            raise TimeoutError("the dataset's file list did not appear")
        frame = found[0]
        # The table draws only the rows in view, so walk it by scrolling.
        holder = frame.locator(".tabulator-tableholder").first
        seen, kept = set(), 0
        for _ in range(1000):
            rows = frame.locator(".tabulator-row")
            fresh = False
            for i in range(rows.count()):
                row = rows.nth(i)
                name = row.locator(".tabulator-cell").nth(1).inner_text().strip()
                if not name or name in seen:
                    continue
                seen.add(name)
                fresh = True
                want = matches(name, pattern) and (limit is None or kept < int(limit))
                box = row.locator("input[type=checkbox]")
                if box.count() and box.is_checked() != want:
                    box.click()
                kept += want
            at_end = holder.evaluate(
                "h => h.scrollTop + h.clientHeight >= h.scrollHeight - 2")
            if at_end and not fresh:
                break
            holder.evaluate("h => { h.scrollTop += h.clientHeight * 0.8; }")
            frame.wait_for_timeout(300)
        if not kept:
            raise ValueError(f"no file of the dataset matches {pattern!r}")

    @staticmethod
    def _file_table(frame) -> bool:
        """Whether a frame holds the file table of a looked-up dataset."""
        try:
            return bool(frame.locator(".tabulator-row").count()) and "File" in \
                frame.evaluate("() => document.body.innerText")
        except Exception:
            return False

    def do_run(self, arg):
        arg = arg or {}
        page, d = self.d.page, self.d
        if arg.get("name"):
            page.get_by_placeholder(re.compile("name", re.I)).first.fill(arg["name"])
        # The button's name starts with its icon's text (play_arrow).
        d.timed("Run analysis", lambda: page.get_by_role(
            "button", name=re.compile(r"Run analysis$")).first.click())
        d.wait_for(f"Run {arg.get('name', '')}".strip(), self._run_done,
                   timeout=float(arg.get("timeout", 6 * 3600)), every=15)
        d.screenshot("Run finished")

    def _run_done(self) -> bool:
        text = self.text()
        return any(s in text for s in (
            "Workflow completed successfully", "Status: Failed", "Status: Error",
            "Status: Cancelled"))


def record(name: str, base: str, workspace: str, out: Path, headed: bool = False) -> Path:
    spec = load(name)
    folder = Path(out, name)
    folder.mkdir(parents=True, exist_ok=True)
    workspace = spec.get("workspace", workspace)
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=CHROMIUM, headless=not headed)
        ctx = browser.new_context(viewport=SIZE)
        page = ctx.new_page()
        rec = Recording(name)
        cast = Screencast(page, rec, Path(folder, "frames"))
        d = Driver(page, rec, Path(folder, "shots"), phase="")
        s = Session(d, base, workspace)
        failed = ""
        try:
            for step in spec["steps"]:
                (kind, arg), = step.items()
                s.step(kind, arg)
        except Exception as exc:  # keep what was recorded so far
            failed = f"{type(exc).__name__}: {exc}"
            d.screenshot("Failed here")
            rec.events.append(Event(d.phase, "error", rec.now(), rec.now(), 0.0,
                                    "error", note=failed[:500]))
        page.wait_for_timeout(1000)
        cast.stop()
        ctx.close()
        browser.close()
    rec.save(folder)
    actions = [e.__dict__ for e in rec.events if e.kind == "action"]
    Path(folder, "latency.json").write_text(json.dumps(
        {"scenario": name, "base": base, "failed": failed, "actions": actions}, indent=1))
    print(f"{name}: {len(actions)} actions, {len(cast.frames)} frames in {folder}"
          + (f", FAILED: {failed}" if failed else ""))
    return folder


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("scenario")
    ap.add_argument("--url", default="http://localhost:8501")
    ap.add_argument("--workspace", default=None,
                    help="workspace name; default: reanalysis-<scenario>")
    ap.add_argument("--out", type=Path, default=Path("reanalysis-out"))
    ap.add_argument("--headed", action="store_true")
    a = ap.parse_args()
    ws = a.workspace or re.sub(r"[^a-z0-9-]", "-", f"reanalysis-{a.scenario}".lower())
    record(a.scenario, a.url, ws, a.out, a.headed)


if __name__ == "__main__":
    main()

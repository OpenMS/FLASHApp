"""Drive a FLASHApp instance in a browser and time what the user waits for.

Every action is timed from the moment it is sent until the page stops changing:
Streamlit has finished its rerun and no element of the page, nor of any
component frame (the OpenMS-Insight plots and tables run in iframes), has
changed for ``QUIET`` seconds. That end point is what a user perceives as
"done", so the latency recorded is the wait they had.
"""

from __future__ import annotations

import json
import re
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path

QUIET = 1.5  # seconds without a change before a page counts as settled
# Streamlit shows its running indicator only after a delay, so a rerun that has
# not sent anything yet looks idle; the quiet time must be longer than that
# delay. It does not add to the latency: that ends at the last change.
POLL = 0.1

# Installed once in each frame: remembers the time (Date.now(), shared by all
# frames) of the last change of the frame's document.
_OBSERVER = """
() => {
  if (window.__flashMut === undefined) {
    window.__flashMut = Date.now();
    new MutationObserver(() => { window.__flashMut = Date.now(); })
      .observe(document, {subtree: true, childList: true, attributes: true,
                          characterData: true});
  }
  return window.__flashMut;
}
"""


@dataclass
class Event:
    """One timed step of a recording."""

    phase: str
    label: str
    start: float  # seconds since the recording started
    end: float
    latency: float  # seconds the user waited for the page to settle
    kind: str = "action"  # action | wait | chapter
    note: str = ""
    shot: str = ""


@dataclass
class Recording:
    name: str
    started: float = field(default_factory=time.time)
    events: list[Event] = field(default_factory=list)

    def now(self) -> float:
        return round(time.time() - self.started, 3)

    def save(self, folder: Path) -> None:
        folder.mkdir(parents=True, exist_ok=True)
        data = {"name": self.name, "started": self.started,
                "events": [asdict(e) for e in self.events]}
        Path(folder, "events.json").write_text(json.dumps(data, indent=1))


def watch(page) -> None:
    """Count messages from the server as activity (a rerun streaming)."""
    page._flash_ws = 0.0

    def on_socket(ws):
        def seen(_payload):
            page._flash_ws = time.time()
        ws.on("framereceived", seen)

    page.on("websocket", on_socket)


def _last_change(page) -> float:
    """Latest change time over the page and all its frames, in seconds."""
    latest = getattr(page, "_flash_ws", 0.0)
    for frame in page.frames:
        try:
            latest = max(latest, frame.evaluate(_OBSERVER) / 1000.0)
        except Exception:  # a frame that went away or is cross-origin
            continue
    return latest


# A component frame has drawn something: text, a plot or a table, and shows no
# loading placeholder.
_FRAME_READY = """
() => {
  const b = document.body;
  if (!b || document.readyState !== 'complete') return false;
  if (/Loading\\.\\.\\.|Loading…/.test(b.innerText)) return false;
  return b.innerText.trim().length > 0
      || document.querySelector('svg, canvas, img') !== null;
}
"""

_VISIBLE_IFRAMES = """
() => [...document.querySelectorAll('iframe')].filter(f => {
  const r = f.getBoundingClientRect();
  return r.width > 0 && r.height > 0 && getComputedStyle(f).visibility !== 'hidden';
}).length
"""


def _running(page) -> bool:
    return page.locator('[data-testid="stStatusWidget"]').count() > 0


def pending(page) -> int:
    """Number of visible component frames that have not drawn yet."""
    try:
        visible = page.evaluate(_VISIBLE_IFRAMES)
    except Exception:
        return 1
    ready = 0
    for frame in page.frames[1:]:
        try:
            box = frame.frame_element().bounding_box()
            if not box or box["width"] == 0 or box["height"] == 0:
                continue
            if frame.evaluate(_FRAME_READY):
                ready += 1
        except Exception:
            continue
    return max(0, visible - ready)


def settle(page, since: float, timeout: float = 120.0) -> float:
    """Wait until the page is settled; return when it last changed."""
    deadline = time.time() + timeout
    page.wait_for_timeout(POLL * 1000)
    while time.time() < deadline:
        last = _last_change(page)
        if (not _running(page) and time.time() - max(last, since) >= QUIET
                and pending(page) == 0):
            return max(last, since)
        page.wait_for_timeout(POLL * 1000)
    return time.time()


class Screencast:
    """The page filmed through the browser's screencast.

    Frames arrive when the page changes, each with the time it was painted,
    and are written as JPEG to ``folder``; ``stop()`` writes ``frames.json``
    (file and seconds since the recording started) for ``cut.py``. Waits in
    the driver use ``page.wait_for_timeout`` so frames keep coming during them.
    """

    def __init__(self, page, rec: Recording, folder: Path, quality: int = 80):
        self.rec = rec
        self.folder = folder
        folder.mkdir(parents=True, exist_ok=True)
        self.frames: list[dict] = []
        self.cdp = page.context.new_cdp_session(page)
        self.cdp.on("Page.screencastFrame", self._frame)
        size = page.viewport_size or {"width": 1600, "height": 1000}
        self.cdp.send("Page.startScreencast", {
            "format": "jpeg", "quality": quality,
            "maxWidth": size["width"], "maxHeight": size["height"],
            "everyNthFrame": 1})

    def _frame(self, params: dict) -> None:
        import base64
        name = f"{len(self.frames):06d}.jpg"
        Path(self.folder, name).write_bytes(base64.b64decode(params["data"]))
        stamp = params.get("metadata", {}).get("timestamp") or time.time()
        self.frames.append({"file": name, "t": round(stamp - self.rec.started, 3)})
        try:
            self.cdp.send("Page.screencastFrameAck", {"sessionId": params["sessionId"]})
        except Exception:
            pass

    def stop(self) -> None:
        try:
            self.cdp.send("Page.stopScreencast")
        except Exception:
            pass
        Path(self.folder, "frames.json").write_text(json.dumps(self.frames))


class Driver:
    """Timed actions on one page; each records an Event."""

    def __init__(self, page, rec: Recording, shots: Path, phase: str = ""):
        self.page = page
        self.rec = rec
        self.shots = shots
        self.phase = phase
        watch(page)
        shots.mkdir(parents=True, exist_ok=True)

    # -- bookkeeping ---------------------------------------------------
    def chapter(self, title: str) -> None:
        t = self.rec.now()
        self.rec.events.append(Event(self.phase, title, t, t, 0.0, "chapter"))

    def timed(self, label: str, act, timeout: float = 120.0, shot: bool = True,
              note: str = "") -> Event:
        start_wall = time.time()
        act()
        end_wall = settle(self.page, start_wall, timeout)
        ev = Event(self.phase, label, round(start_wall - self.rec.started, 3),
                   round(time.time() - self.rec.started, 3),
                   round(end_wall - start_wall, 3), note=note)
        if shot:
            name = f"{len(self.rec.events):03d}-{_slug(label)}.png"
            self.page.screenshot(path=str(Path(self.shots, name)))
            ev.shot = name
        self.rec.events.append(ev)
        return ev

    def wait_for(self, label: str, done, timeout: float, every: float = 5.0) -> Event:
        """A long wait (an import, a run): kept in the video, sped up."""
        start = self.rec.now()
        deadline = time.time() + timeout
        ok = False
        while time.time() < deadline:
            if done():
                ok = True
                break
            self.page.wait_for_timeout(every * 1000)
        ev = Event(self.phase, label, start, self.rec.now(),
                   round(self.rec.now() - start, 3), "wait",
                   note="" if ok else "timed out")
        self.rec.events.append(ev)
        return ev

    # -- actions -------------------------------------------------------
    def open(self, url: str, label: str = "Open page") -> Event:
        ev = self.timed(label, lambda: self.page.goto(url), timeout=600)
        self.decline_tracking()
        return ev

    def decline_tracking(self, wait: float = 5.0) -> bool:
        """Answer the tracking consent banner of an online site with "I decline".

        The banner (a component frame) covers the page until it is answered,
        once per session; a site without analytics never shows it. Not timed:
        it is not part of what a scenario measures, and recordings never count
        as visits.
        """
        deadline = time.time() + wait
        while time.time() < deadline:
            for frame in self.page.frames:
                button = frame.get_by_role("button", name="I decline")
                try:
                    if button.count() and button.first.is_visible():
                        button.first.click()
                        self.page.wait_for_timeout(1000)
                        return True
                except Exception:  # a frame that went away while looking
                    continue
            self.page.wait_for_timeout(250)
        return False

    def menu(self, title: str) -> Event:
        nav = self.page.locator('[data-testid="stSidebarNav"]')
        return self.timed(f"Open {title}",
                          lambda: nav.get_by_text(title, exact=True).click())

    def button(self, name: str, scope=None, exact: bool = False) -> Event:
        where = scope or self.page
        return self.timed(name, lambda: where.get_by_role(
            "button", name=name, exact=exact).first.click())

    def segment(self, option: str, scope=None) -> Event:
        """Pick an option of a segmented control (a view, a choice)."""
        where = scope or self.page.locator('[data-testid="stMain"]')
        return self.timed(option, lambda: where.locator(
            '[data-testid="stButtonGroup"] button').filter(
                has_text=re.compile(rf"^\W*{re.escape(option)}\W*$")).first.click())

    def view(self, name: str) -> Event:
        """Open a view of the view bar (a component frame of its own)."""
        def act():
            # The bar is a component frame that may still be loading after the
            # page settled; waiting for it counts as part of this action.
            deadline = time.time() + 60
            while True:
                frame = next((f for f in self.page.frames
                              if "view_bar" in f.url), None)
                if frame is not None:
                    target = frame.get_by_text(name, exact=True).first
                    if target.count():
                        break
                if time.time() > deadline:
                    raise TimeoutError(f"no view bar with the view {name!r}")
                self.page.wait_for_timeout(200)
            target.click()
        return self.timed(f"View: {name}", act)

    def experiment(self, label: str, field: str = "choose experiment") -> Event:
        return self.selectbox(field, label)

    def checkbox(self, label: str, on: bool) -> Event | None:
        box = self.page.get_by_role("checkbox", name=label)
        ev = None
        # A rerun still under way can turn the box back; look again after it.
        for _ in range(3):
            self.page.wait_for_timeout(1000)
            if box.is_checked() == on:
                return ev
            ev = self.timed(f"{label}: {'on' if on else 'off'}",
                            lambda: box.locator("..").click())
        return ev

    def selectbox(self, label: str, option: str) -> Event:
        def act():
            # The combobox, not the help button that shares its label
            box = self.page.get_by_role("combobox", name=re.compile(rf"{re.escape(label)}$")).first
            box.click()
            self.page.get_by_role("option", name=option).first.click()
        return self.timed(f"{label}: {option}", act)

    def table_row(self, title: str, row: int) -> Event:
        """Click a row of an Insight table found by the title above it."""
        def act():
            frame = _insight_frame(self.page, title)
            frame.locator(".tabulator-row").nth(row).click()
        return self.timed(f"{title}: row {row + 1}", act)

    def screenshot(self, label: str) -> None:
        name = f"{len(self.rec.events):03d}-{_slug(label)}.png"
        self.page.screenshot(path=str(Path(self.shots, name)), full_page=True)
        t = self.rec.now()
        self.rec.events.append(Event(self.phase, label, t, t, 0.0, "shot", shot=name))


def _insight_frame(page, title: str):
    for frame in page.frames:
        try:
            if frame.get_by_text(title).count():
                return frame
        except Exception:
            continue
    raise LookupError(f"no component titled {title!r}")


def _slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "-", text).strip("-").lower()[:40]

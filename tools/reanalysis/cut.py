"""Cut a recorded scenario into a summary video.

    python tools/reanalysis/cut.py reanalysis-out/<scenario> [--title ...] [--fps 25]

Reads ``frames/`` and ``events.json`` written by ``record.py`` and writes
``summary.mp4`` next to them:

* a title card, then one card per chapter;
* every click at real speed, with its label and a stopwatch that runs while the
  user waits and stops when the page has settled (red when over budget), so the
  video shows the latency as the user feels it;
* long waits (an import, a run) and the time between steps fast-forwarded,
  marked "Fast-forward 40×" with the time that passed;
* a closing card with the slowest actions.

Frames are composed with Pillow and piped to ffmpeg once; a frame that repeats
is not drawn again.
"""

from __future__ import annotations

import argparse
import bisect
import json
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, str(Path(__file__).resolve().parent))
from report import budget_for, budgets  # noqa: E402

FONT = "/usr/share/fonts/opentype/inter/Inter-SemiBold.otf"
FONT_REGULAR = "/usr/share/fonts/opentype/inter/Inter-Regular.otf"
BLUE = (31, 58, 214)
NAVY = (14, 22, 56)
RED = (214, 40, 40)
GREEN = (22, 140, 80)
WHITE = (255, 255, 255)

ACTION_MAX = 8.0     # seconds of an action shown at real speed, the rest is sped up
WAIT_TARGET = 5.0    # a long wait is shown in about this many seconds
GAP_SPEED = 6.0      # time between steps
CARD = 2.2           # seconds of a chapter card


def scenario_spec(name: str) -> dict:
    import yaml
    path = Path(Path(__file__).resolve().parent, "scenarios.yaml")
    return (yaml.safe_load(path.read_text()) or {}).get("scenarios", {}).get(name, {})


def font(size: int, regular: bool = False):
    try:
        return ImageFont.truetype(FONT_REGULAR if regular else FONT, size)
    except OSError:
        return ImageFont.load_default()


@dataclass
class Segment:
    src_start: float
    src_end: float
    speed: float
    kind: str = "gap"           # gap | action | wait | card
    label: str = ""
    latency: float = 0.0
    budget: float = 1.0
    card: tuple = ()            # (title, subtitle) for a card

    @property
    def length(self) -> float:
        if self.kind == "card":
            return CARD
        return max(0.0, self.src_end - self.src_start) / self.speed


def plan(events: list[dict], total: float, table: dict, title: str,
         subtitle: str) -> list[Segment]:
    """The summary's timeline as segments of the recording."""
    segs = [Segment(0, 0, 1, "card", card=(title, subtitle))]
    cursor = 0.0

    def gap(until: float):
        nonlocal cursor
        if until - cursor > 0.05:
            segs.append(Segment(cursor, until, GAP_SPEED))
        cursor = max(cursor, until)

    for ev in events:
        if ev["kind"] == "chapter":
            gap(ev["start"])
            segs.append(Segment(ev["start"], ev["start"], 1, "card",
                                card=(ev["label"], title)))
        elif ev["kind"] == "action":
            start = max(cursor, ev["start"] - 0.3)
            gap(start)
            settled = ev["start"] + ev["latency"]
            end = min(ev["end"], settled + 1.2) if ev["end"] > settled else settled + 1.2
            budget = budget_for(ev["label"], table)
            real_end = min(end, start + ACTION_MAX)
            segs.append(Segment(start, real_end, 1, "action", ev["label"],
                                ev["latency"], budget))
            if end > real_end:  # a very slow action: the rest fast-forwarded
                segs.append(Segment(real_end, end, max(2.0, (end - real_end) / 2),
                                    "action", ev["label"], ev["latency"], budget))
            cursor = end
        elif ev["kind"] in ("wait", "error"):
            gap(ev["start"])
            span = max(0.0, ev["end"] - ev["start"])
            if span > 0:
                speed = max(1.0, span / WAIT_TARGET)
                segs.append(Segment(ev["start"], ev["end"], speed, "wait", ev["label"],
                                    span))
            cursor = max(cursor, ev["end"])
    gap(total)
    return segs


class Frames:
    def __init__(self, folder: Path):
        self.folder = folder
        self.items = json.loads(Path(folder, "frames.json").read_text())
        self.times = [f["t"] for f in self.items]

    def at(self, t: float) -> str:
        i = max(0, bisect.bisect_right(self.times, t) - 1)
        return self.items[i]["file"] if self.items else ""


def _pill(draw, xy, text, fnt, fill, color=WHITE, pad=(18, 10)):
    x, y = xy
    box = draw.textbbox((0, 0), text, font=fnt)
    w, h = box[2] - box[0], box[3] - box[1]
    rect = (x, y, x + w + 2 * pad[0], y + h + 2 * pad[1])
    draw.rounded_rectangle(rect, radius=(rect[3] - rect[1]) // 2, fill=fill)
    draw.text((x + pad[0], y + pad[1] - box[1]), text, font=fnt, fill=color)
    return rect


def card(size, title: str, subtitle: str) -> Image.Image:
    img = Image.new("RGB", size, NAVY)
    d = ImageDraw.Draw(img)
    w, h = size
    d.rectangle((0, h - 12, w, h), fill=BLUE)
    t = font(64)
    box = d.textbbox((0, 0), title, font=t)
    d.text(((w - (box[2] - box[0])) / 2, h / 2 - 70), title, font=t, fill=WHITE)
    if subtitle:
        s = font(30, regular=True)
        box = d.textbbox((0, 0), subtitle, font=s)
        d.text(((w - (box[2] - box[0])) / 2, h / 2 + 20), subtitle, font=s,
               fill=(190, 200, 235))
    return img


def overlay(base: Image.Image, seg: Segment, t_src: float) -> Image.Image:
    img = base.convert("RGB").copy()
    d = ImageDraw.Draw(img, "RGBA")
    w, h = img.size
    big, small = font(30), font(24, regular=True)
    if seg.kind == "action":
        waited = min(seg.latency, max(0.0, t_src - (seg.src_start + 0.3)))
        done = waited >= seg.latency
        over = seg.latency > seg.budget
        color = (RED if over else GREEN) if done else BLUE
        _pill(d, (40, h - 92), seg.label, big, (14, 22, 56, 225))
        stamp = (f"Ready after {waited:.1f} s" if done else f"Waiting {waited:4.1f} s") + (f" (budget {seg.budget:g} s)" if done else "")
        box = d.textbbox((0, 0), stamp, font=big)
        _pill(d, (w - (box[2] - box[0]) - 80, h - 92), stamp, big, color)
        if seg.speed > 1:
            ff = f"Fast-forward {seg.speed:.0f}×"
            fb = d.textbbox((0, 0), ff, font=big)
            _pill(d, (w - (fb[2] - fb[0]) - 80, 30), ff, big, (14, 22, 56, 225))
    elif seg.kind in ("wait", "gap") and seg.speed > 1.5:
        text = f"Fast-forward {seg.speed:.0f}×"
        if seg.kind == "wait":
            mins, secs = divmod(int(t_src - seg.src_start), 60)
            text += f"   {seg.label}   {mins}:{secs:02d}"
        box = d.textbbox((0, 0), text, font=big)
        _pill(d, (w - (box[2] - box[0]) - 80, 30), text, big, (14, 22, 56, 225))
    return img


def closing(size, events: list[dict], table: dict, title: str) -> Image.Image:
    img = Image.new("RGB", size, NAVY)
    d = ImageDraw.Draw(img)
    w, h = size
    d.text((120, 90), f"{title}: what the user waited for", font=font(48), fill=WHITE)
    actions = sorted((e for e in events if e["kind"] == "action"),
                     key=lambda e: -e["latency"])[:10]
    y = 200
    row = font(30, regular=True)
    for e in actions:
        limit = budget_for(e["label"], table)
        color = RED if e["latency"] > limit else (120, 220, 160)
        d.text((120, y), f"{e['latency']:5.1f} s", font=font(30), fill=color)
        d.text((300, y), e["label"][:80], font=row, fill=WHITE)
        y += 62
    n = sum(1 for e in events if e["kind"] == "action")
    slow = sum(1 for e in events if e["kind"] == "action"
               and e["latency"] > budget_for(e["label"], table))
    d.text((120, h - 110), f"{slow} of {n} actions over their budget", font=font(32),
           fill=(190, 200, 235))
    return img


def cut(folder: Path, title: str = "", subtitle: str = "", fps: int = 25) -> Path:
    data = json.loads(Path(folder, "events.json").read_text())
    events = data["events"]
    frames = Frames(Path(folder, "frames"))
    table = budgets()
    total = max([f["t"] for f in frames.items] + [e["end"] for e in events] + [0])
    spec = scenario_spec(data.get("name", folder.name))
    title = title or spec.get("title") or data.get("name", folder.name)
    subtitle = subtitle or spec.get("paper", "")
    segs = plan(events, total, table, title, subtitle)
    first = Image.open(Path(frames.folder, frames.items[0]["file"]))
    size = (first.width - first.width % 2, first.height - first.height % 2)
    out = Path(folder, "summary.mp4")
    ff = subprocess.Popen(
        ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
         "-s", f"{size[0]}x{size[1]}", "-r", str(fps), "-i", "-",
         "-c:v", "libx264", "-preset", "medium", "-crf", "23", "-pix_fmt", "yuv420p",
         "-movflags", "+faststart", str(out)], stdin=subprocess.PIPE)
    last_key, last_bytes = None, b""

    def emit(key, make):
        nonlocal last_key, last_bytes
        if key != last_key:
            last_bytes = make().resize(size).tobytes()
            last_key = key
        ff.stdin.write(last_bytes)

    cache: dict[str, Image.Image] = {}

    def source(name: str) -> Image.Image:
        if name not in cache:
            cache.clear()
            cache[name] = Image.open(Path(frames.folder, name)).convert("RGB")
        return cache[name]

    for seg in segs:
        n = max(1, round(seg.length * fps))
        if seg.kind == "card":
            for _ in range(n):
                emit(("card",) + seg.card, lambda s=seg: card(size, *s.card))
            continue
        for i in range(n):
            t = seg.src_start + i / fps * seg.speed
            name = frames.at(t)
            if seg.kind == "action":
                waited = min(seg.latency, max(0.0, t - (seg.src_start + 0.3)))
                key = (name, seg.kind, seg.label, round(waited, 1), seg.speed)
            elif seg.kind == "wait":
                key = (name, seg.kind, int(t - seg.src_start))
            else:
                key = (name, seg.kind, seg.speed > 1.5)
            emit(key, lambda nm=name, s=seg, tt=t: overlay(source(nm), s, tt))
    end = closing(size, events, table, title)
    for _ in range(int(4 * fps)):
        emit(("closing",), lambda: end)
    ff.stdin.close()
    ff.wait()
    seconds = sum(s.length for s in segs) + 4
    print(f"{out}: {seconds:.0f} s from {total:.0f} s recorded")
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("folder", type=Path)
    ap.add_argument("--title", default="")
    ap.add_argument("--subtitle", default="")
    ap.add_argument("--fps", type=int, default=25)
    a = ap.parse_args()
    cut(a.folder, a.title, a.subtitle, a.fps)


if __name__ == "__main__":
    main()

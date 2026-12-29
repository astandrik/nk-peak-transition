"""Generate three original vector figures. Run in a working copy of this repository.
Python 3.12 plus ReportLab. No network calls or manuscript inputs."""

from math import erfc
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas

base = Path(__file__).resolve().parent / "figures"
base.mkdir(exist_ok=True)
navy = "#19364B"
sea = "#00695E"
pale = "#E0F1EB"
blue = "#DBE7EE"
grey = "#506572"
rule = "#B8C9D0"
grid = "#DCE5E9"
white = "#FFFFFF"
rust = "#91410B"
cream = "#F8EBDD"


def page(name, height, title):
    global c
    c = canvas.Canvas(
        str(base / (name + ".pdf")),
        pagesize=(426, height),
        invariant=1,
        pageCompression=1,
    )
    c.setTitle(title)
    c.setAuthor("Anton Standrik")


def label(x, y, s, sz=9, co=navy, weight=False, align="start", font="Helvetica"):
    fn = font + ("-Bold" if weight else "")
    c.setFont(fn, sz)
    c.setFillColor(HexColor(co))
    w = c.stringWidth(s, fn, sz)
    left = {"start": x, "mid": x - w / 2, "end": x - w}[align]
    assert 0 <= left and left + w <= 426 + 0.01, (s, left, w)
    c.drawString(left, y, s)


def mid(x, y, s, sz=9, co=navy, weight=False, font="Helvetica"):
    label(x, y, s, sz, co, weight, "mid", font)


def rect(x, y, w, h, co, radius=2):
    c.setFillColor(HexColor(co))
    c.roundRect(x, y, w, h, radius, fill=1, stroke=0)


def edge(x1, y1, x2, y2, co=rule, width=0.7):
    c.setLineWidth(width)
    c.setStrokeColor(HexColor(co))
    c.line(x1, y1, x2, y2)


def dot(x, y, co, r=2.3):
    c.setFillColor(HexColor(co))
    c.circle(x, y, r, fill=1, stroke=0)


page("matching", 107, "A perfect matching of a three-bit address cube")
edge(0, 104, 426, 104)
for pos, (a, b, description) in enumerate(
    [
        ("000", "110", "Centre and unused"),
        ("100", "010", "Two competitors"),
        ("001", "111", "Competitor and unused"),
        ("101", "011", "Both unused"),
    ]
):
    x = 53.25 + pos * 106.5
    if pos == 1:
        rect(x - 49, 4, 98, 96, pale, 3)
    if pos > 0:
        edge(x - 53.25, 11, x - 53.25, 93, grid)
    edge(x, 40, x, 72, sea if pos == 1 else grey, 1.4)
    for word, y in ((a, 70), (b, 32)):
        color = sea if pos == 1 else navy if word.count("1") <= 1 else blue
        rect(x - 24, y, 48, 21, color, 2)
        mid(x, y + 6.8, word, 11, white if color != blue else navy, True, "Courier")
    mid(x, 13, description, 8.25, sea if pos == 1 else navy, pos == 1)
edge(0, 0.6, 426, 0.6)
c.save()

page("cover", 126, "A deterministic disjoint cover of overlapping windows")


def xx(i):
    return 3 + 17.5 * i


for j in range(24):
    mid(xx(j) + 7.7, 42, str(j), 7.7, grey)
    rect(xx(j), 53, 15.5, 12, grid, 1.2)
    edge(xx(j) + 7.7, 67, xx(j) + 7.7, 100, grid, 0.45)
label(3, 113, "Matching windows", 9.6, navy, True)
label(422, 113, "Five sites per window", 8.7, grey, False, "end")
for start, v, core in [(1, 92, True), (4, 77, False), (8, 92, False), (11, 77, True)]:
    rect(xx(start), v, 17.5 * 5 - 2, 9, navy if core else "#78B4A9", 1.5)
    mid(
        xx(start) + 42.75,
        v + 2,
        "core" if core else "overlap",
        7,
        white if core else navy,
        True,
    )
for a, t, name, col, fg in [
    (1, 5, "Core", navy, white),
    (6, 3, "Tail", pale, sea),
    (9, 2, "Tail", pale, sea),
    (11, 5, "Core", navy, white),
    (17, 5, "Partial", cream, rust),
]:
    rect(xx(a), 51, t * 17.5 - 2, 17, col, 1)
    mid(xx(a) + t * 8.75 - 1, 56.8, name, 8.1, fg, True)
edge(xx(8) + 7.7, 38, xx(8) + 7.7, 28, sea, 1.1)
dot(xx(8) + 7.7, 38, sea, 1.65)
edge(xx(8) + 7.7, 28, xx(8) + 14, 28, sea, 0.9)
label(xx(8) + 17, 25, "Site 8 belongs to the tail on its left.", 8.6, sea)
edge(0, 14, 426, 14, rule, 0.55)
label(3, 2, "Disjoint pieces", 9, navy, True)
label(422, 2, "Two cores, two tails and one partial conflict", 8.45, grey, False, "end")
c.save()

page("blocks", 175, "Limiting overlap for independent modules")
x0, x1, y0, y1 = 36, 419, 27, 151


def px(s):
    return x0 + (s + 9) * (x1 - x0) / 18


def py(u):
    return y0 + u * (y1 - y0)


def profile(s):
    return erfc(2 ** (-s / 2) / 4)


label(x0, 164, "Limiting overlap", 9.3, navy, True)
label(x1, 164, "Independent modules", 9, grey, False, "end")
for value in (0, 0.25, 0.5, 0.75, 1):
    edge(x0, py(value), x1, py(value), rule if not value else grid)
    label(x0 - 7, py(value) - 2.8, ("%g" % value), 8.2, grey, False, "end")
edge(x0, y0, x0, y1, rule)
for x in range(-8, 9, 2):
    edge(px(x), y0 - 3, px(x), y0, grey, 0.6)
    mid(px(x), y0 - 13, str(x), 8, grey)
mid(
    (x0 + x1) / 2,
    1,
    "Offset of the module size from log base two of the ring length",
    8.6,
    navy,
)
c.setDash(2, 2)
edge(px(0), y0, px(0), py(profile(0)), rust, 0.75)
edge(x0, py(profile(0)), px(0), py(profile(0)), rust, 0.75)
c.setDash()
g = c.beginPath()
for i in range(721):
    x = -9 + i / 40
    (g.moveTo if i == 0 else g.lineTo)(px(x), py(profile(x)))
c.setStrokeColor(HexColor(sea))
c.setLineWidth(1.65)
c.drawPath(g, stroke=1, fill=0)
dot(px(0), py(profile(0)), rust, 2.7)
label(
    px(0) + 7, py(profile(0)) - 10, "%.3f at offset zero" % profile(0), 8.5, rust, True
)
c.save()

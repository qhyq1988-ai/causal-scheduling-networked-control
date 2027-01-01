"""Deterministic PDF and SVG figures driven by the current run's tables."""

import csv
from fractions import Fraction
from pathlib import Path
from xml.sax.saxutils import escape

import reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

for font, file in [("Regular", "Vera.ttf"), ("Bold", "VeraBd.ttf")]:
    pdfmetrics.registerFont(
        TTFont(font, str(Path(reportlab.__file__).parent / "fonts" / file))
    )
INK = "#132E44"
TEAL = "#007365"
ORANGE = "#B44319"
GREY = "#496075"
LIGHT = "#D6E1E6"
L, R, TOP, BASE = 47, 476, 80, 248
W, H = 596, 318
OUT = Path("figures")
OUT.mkdir(exist_ok=False)


def dataset(name):
    with Path("tables", name + ".csv").open() as f:
        return list(csv.DictReader(f))


def text(x, y, t, col=INK, size=11, bold=False, align=0):
    t = str(t)
    c.setFillColor(col)
    c.setFont("Bold" if bold else "Regular", size)
    [c.drawString, c.drawCentredString, c.drawRightString][align](x, H - y, t)
    anchor = ("start", "middle", "end")[align]
    svg.append(
        f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" font-size="{size}" font-weight="{700 if bold else 400}" fill="{col}">{escape(t)}</text>'
    )


def line(pts, col=LIGHT, width=0.8, dash=()):
    c.setStrokeColor(col)
    c.setLineWidth(width)
    c.setDash(list(dash))
    c.setLineJoin(1)
    path = c.beginPath()
    path.moveTo(pts[0][0], H - pts[0][1])
    for x, y in pts[1:]:
        path.lineTo(x, H - y)
    c.drawPath(path, stroke=1, fill=0)
    coord = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
    extra = ' stroke-dasharray="' + " ".join(map(str, dash)) + '"' if dash else ""
    svg.append(
        f'<polyline points="{coord}" fill="none" stroke="{col}" stroke-width="{width}" stroke-linejoin="round"{extra}/>'
    )


def mark(x, y, col, r=3, shape="circle"):
    if shape == "square":
        c.setFillColor(col)
        c.rect(x - r, H - y - r, 2 * r, 2 * r, fill=1, stroke=0)
        svg.append(
            f'<rect x="{x - r:.2f}" y="{y - r:.2f}" width="{2 * r}" height="{2 * r}" fill="{col}"/>'
        )
    else:
        c.setFillColor(col)
        c.circle(x, H - y, r, fill=1, stroke=0)
        svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{col}"/>')


def start(file, title, desc, unit, xunit):
    global c, svg, name
    name = file
    c = canvas.Canvas(
        str(OUT / (name + ".pdf")),
        pagesize=(W, H),
        invariant=1,
        initialFontName="Regular",
    )
    c.setTitle(title)
    c.setAuthor("Causal scheduling research project")
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="DejaVu Sans, Arial, sans-serif" role="img"><title>{escape(title)}</title><desc>{escape(desc)}</desc><rect width="100%" height="100%" fill="white"/>'
    ]
    text(16, 24, name[:2], TEAL, 12, True)
    text(47, 24, title, INK, 16, True)
    text(47, 43, desc, GREY, 10.5)
    text(L, 65, unit, GREY, 10, True)
    text((L + R) / 2, 281, xunit, GREY, 10, True, 1)


def finish(note):
    line([(16, 292), (580, 292)])
    text(16, 309, note, GREY, 10)
    c.showPage()
    c.save()
    (OUT / (name + ".svg")).write_text(
        "\n".join(svg + ["</svg>"]) + "\n", encoding="utf8", newline="\n"
    )


def axes(a, b, u, xticks, yticks):
    global X, Y

    def X(x):
        return L + (R - L) * (float(x) - a) / (b - a)

    def Y(y):
        return BASE - (BASE - TOP) * float(y) / u

    for y in yticks:
        line([(L, Y(y)), (R, Y(y))])
        text(L - 8, Y(y) + 3.5, f"{y:g}", GREY, 10, False, 2)
    for x, tick in xticks:
        line([(X(x), BASE), (X(x), BASE + 4)], GREY)
        text(X(x), BASE + 16, tick, GREY, 10, False, 1)
    line([(L, TOP), (L, BASE), (R, BASE)], GREY)


def legend(x, y, tag, col, dash=()):
    line([(x, y - 3), (x + 18, y - 3)], col, 2, dash)
    text(x + 23, y, tag, col, 10, True)


def ticks(*args):
    return [(x, x) for x in args]


def curve(pairs, color, dash=(), w=1.65):
    line([(X(x), Y(y)) for x, y in pairs], color, w, dash)


def endpoint(y, t, col, shift=0):
    mark(R, Y(y), col, 2.7)
    text(R + 9, Y(y) + 3 + shift, t, col, 10, True)


pulse = dataset("E1_pulses")
start(
    "E1_deadline",
    "When does the second slot arrive in time?",
    "Both bits are released before slot 1. The first axis has a speed limit v and tolerance 1.",
    "Position",
    "Time relative to release",
)
axes(0, 4.5, 2, ticks(0, 1, 2, 3, 4, 4.5), [0, 0.5, 1, 1.5, 2])
for i, x in enumerate([1, 2]):
    line([(X(x), TOP), (X(x), BASE)], GREY, 1, (3, 3))
    text(X(x) - 4, TOP + 13, "slot " + str(i + 1), GREY, 10, True, 2)
curve([(0, 0), (1.5, 0), (3, 2), (4.5, 0)], INK, (5, 4))
text(X(3) + 7, TOP + 3, "reference", INK, 10, True)
for j, (v, col, lab) in enumerate([("3/4", ORANGE, "5/3"), ("1", TEAL, "2")]):
    row = next(p for p in pulse if p["first_speed"] == v and p["payload"] == "truthful")
    d = Fraction(row["first_deadline"])
    assert d == Fraction(lab)
    curve([(d, 0), (3, 1), (4.5, 0)], col, () if j == 0 else (5, 3), 2.3)
    mark(X(d), BASE, col, 3.5)
    text(485, 122 + j * 56, "v = " + v, col, 11, True)
    text(485, 138 + j * 56, "Due at " + lab, col, 10)
    text(485, 153 + j * 56, row["causal"] + " paid", col, 10)
    legend(268 + 110 * j, 65, "v = " + v, col, () if j == 0 else (5, 3))
finish(
    "Equality is feasible. With truthful fields the fixed schedule pays twice at either speed."
)

d = dataset("E2_nested")
start(
    "E2_matched",
    "What does adaptive occupancy save?",
    "Ten commands, one slot per batch, nested legal payloads and a common deadline.",
    "Worst-case paid frames",
    "Released batches N",
)
axes(0, 256, 200, ticks(0, 64, 128, 192, 256), [0, 50, 100, 150, 200])
for key, label, col, style in [
    ("fixed", "Fixed", INK, (5, 3)),
    ("causal", "Causal", TEAL, ()),
]:
    curve([(int(r["N"]), int(r[key])) for r in d], col, style)
    endpoint(int(d[-1][key]), label + " " + d[-1][key], col)
text(R + 9, 113, d[-1]["saving"] + " saved", ORANGE, 11, True)
finish(
    "At N = 256 the causal cost exceeds N/2 by 6. The saving uses the fixed optimum as its baseline."
)

d = dataset("E3_cube")
start(
    "E3_expansion",
    "How much of each batch must be sent?",
    "Complete alphabets under common closure. Each series has its own fixed cost mN.",
    "Paid frames / (mN)",
    "Released batches N",
)
axes(0, 256, 1, ticks(0, 64, 128, 192, 256), [0, 0.25, 0.5, 0.75, 1])
for q, m, col, dash in [(2, 1, INK, ()), (3, 3, ORANGE, (5, 3)), (2, 2, TEAL, ())]:
    a = [
        (int(r["N"]), int(r["causal"]) / int(r["fixed"]))
        for r in d
        if (int(r["q"]), int(r["m"])) == (q, m)
    ]
    curve(a, col, dash)
    endpoint(a[-1][1], f"q={q}, m={m}", col)
    text(R + 9, Y(a[-1][1]) + 16, f"{a[-1][1]:.3f}", col, 10)
finish(
    "The 927 small feasible graphs include 835 below, 60 at and 32 above the expansion threshold 2."
)

d = dataset("E4_excess")
start(
    "E4_excess",
    "How large is the finite-horizon excess?",
    "Exact causal budget minus N/2 at powers of two. All intermediate horizons are in the CSV.",
    "Excess frames",
    "Released batches N  (log scale)",
)
axes(
    1,
    14,
    14,
    [(i, f"{2**i:,}") for i in (1, 3, 5, 7, 9, 11, 14)],
    [0, 2, 4, 6, 8, 10, 12, 14],
)
for key, lab, col, dash, shape, shift in [
    ("nested", "Nested", TEAL, (), "circle", 0),
    ("8_16", "8 inputs", INK, (6, 3), "square", -4),
    ("10_25", "10 inputs", ORANGE, (2, 3), "circle", 5),
]:
    a = [(i, int(d[2**i - 1]["twice_excess_" + key]) / 2) for i in range(1, 15)]
    curve(a, col, dash, 1.8)
    for i, y in a:
        mark(X(i), Y(y), col, 2.2 if col == ORANGE else 3, shape)
    endpoint(a[-1][1], lab + "  " + str(int(a[-1][1])), col, shift)
finish(
    "Each curve uses its own legal graph. Only within-graph comparisons measure scheduling savings."
)

d = dataset("E5_costs")
start(
    "E5_heartbeat",
    "When do payload permissions change the budget?",
    "Binary commands with D = 3 and one optional paid terminal heartbeat. All costs include the tail.",
    "Worst-case paid frames",
    "Released batches N",
)
axes(0, 28, 15, ticks(0, 4, 8, 12, 14, 16, 20, 24, 28), [0, 3, 6, 9, 12, 15])
for free, lab, col, style, shift in [
    ("0", "Truthful", INK, (), -5),
    ("1", "Free", ORANGE, (4, 3), 6),
]:
    a = [
        (int(r["N"]), int(r["causal"]))
        for r in d
        if r["D"] == "3"
        and r["free"] == free
        and r["heartbeat"] == "1"
        and int(r["N"]) <= 28
    ]
    pts = [(0, 0)]
    for x, y in a[1:]:
        pts.extend([(x, pts[-1][1]), (x, y)])
    curve(pts, col, style, 2.4 if free == "0" else 1.5)
    mark(X(14), Y(a[14][1]), col, 3.5)
    endpoint(a[-1][1], lab + " " + str(a[-1][1]), col, shift)
line([(X(14), Y(8)), (X(14), Y(11)), (X(13), Y(11))], GREY)
text(X(13) - 4, Y(11) + 4, "First gap at N = 14", GREY, 10, True, 2)
finish(
    "The first gap is 7 versus 6 frames. The exact long-run rates are 3/7 and 2/5, respectively."
)

d = dataset("E6_bounds")
start(
    "E6_bounds",
    "What can be guaranteed for the nonlinear joint?",
    "Truthful fields and equilibrium start. The green interval brackets the causal optimum.",
    "Frames incl. initialization",
    "Mission duration in seconds",
)
chosen = [r for r in d if float(r["seconds"]) in (12.07, 12.55, 18, 30, 60, 100)]
assert len(chosen) == 6
axes(
    -0.5,
    5.5,
    20,
    list(enumerate(f"{float(r['seconds']):g}" for r in chosen)),
    [0, 5, 10, 15, 20],
)
for i, r in enumerate(chosen):
    lo, hi, fl = [int(r[k]) for k in ("causal_lower", "causal_upper", "fixed_lower")]
    x = X(i)
    line([(x - 7, Y(lo)), (x - 7, Y(hi))], TEAL, 3)
    for a in (lo, hi):
        mark(x - 7, Y(a), TEAL, 3.1)
    mark(x + 7, Y(fl), ORANGE, 3, "square")
    text(
        x - 14,
        Y((lo + hi) / 2) + 3,
        str(lo) if lo == hi else f"{lo}-{hi}",
        TEAL,
        10,
        True,
        2,
    )
    text(x + 14, Y(fl) + 3, fl, ORANGE, 10, True)
legend(252, 65, "Causal bounds", TEAL)
mark(396, 62, ORANGE, 3, "square")
text(405, 65, "Fixed lower bound", ORANGE, 10, True)
finish(
    "A point gives an exact causal optimum. For 100 s the certified interval is 15 to 17 frames."
)

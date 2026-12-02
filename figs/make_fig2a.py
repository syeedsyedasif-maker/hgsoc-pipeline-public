"""Figure 2A (merged 2A + 2B): stage 06 analysis design, as an exact vector panel.

Writes fig2a_stage06_design.svg. Design numbers only (no results).
Canvas 1200 x 760 units, intended to print at 180 mm wide.
"""
import random
import sys
from xml.sax.saxutils import escape

OUT = sys.argv[1] if len(sys.argv) > 1 else "fig2a_stage06_design.svg"
W, H = 1200, 760
FONT = "Arial, Arimo, Helvetica, sans-serif"
MONO = "'DejaVu Sans Mono', Menlo, Consolas, monospace"

INK, INK2, RULE = "#1A1A1A", "#4A4A4A", "#C9C9CF"
COL = {  # Okabe-Ito
    "Malignant": "#D55E00",
    "CAF": "#0072B2",
    "Macrophage": "#009E73",
    "T cell": "#8C8C8C",
    "Endothelial": "#CC79A7",
}
GATE, GATE_BG = "#E69F00", "#FDF4E3"
PRIM, PRIM_BG = "#4B3F9E", "#F3F1FB"
SEC, SEC_BG = "#8C8C8C", "#F6F6F6"

out = []


def add(s):
    out.append(s)


def text(x, y, s, size=15, weight=400, fill=INK, anchor="start", style="normal"):
    add(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
        f'fill="{fill}" text-anchor="{anchor}" font-style="{style}">{escape(s)}</text>')


def rich(x, y, parts, size=15, fill=INK, anchor="start"):
    """parts: list of (string, kind) with kind in {'', 'b', 'm'} (bold, mono)."""
    spans = []
    for s, kind in parts:
        s = escape(s)
        if kind == "b":
            spans.append(f'<tspan font-weight="700">{s}</tspan>')
        elif kind == "m":
            spans.append(f'<tspan font-family="{MONO}" font-size="{size - 1}">{s}</tspan>')
        else:
            spans.append(f"<tspan>{s}</tspan>")
    add(f'<text x="{x}" y="{y}" font-size="{size}" fill="{fill}" '
        f'text-anchor="{anchor}">{"".join(spans)}</text>')


def rect(x, y, w, h, stroke, fill="none", sw=1.2, rx=10, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" '
        f'stroke="{stroke}" stroke-width="{sw}"{d}/>')


def arrow(x1, y1, x2, y2, colour=INK2, sw=1.6):
    add(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{colour}" '
        f'stroke-width="{sw}" marker-end="url(#ah)"/>')


add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
    f'font-family="{FONT}" role="img" aria-label="Stage 06 analysis design: single cells are '
    f'summed into one profile per patient, timepoint and cell type; tests are read in a fixed '
    f'order, positive control first, then two primary tests, then exploratory checks.">')
add('<defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" '
    'markerHeight="7" orient="auto-start-reverse"><path d="M1 1L9 5L1 9z" fill="#4A4A4A"/>'
    '</marker></defs>')
add(f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>')

# ---------------- Column 1: cells become patient profiles ----------------
text(20, 38, "1  Cells become patient profiles", size=19, weight=700)
text(20, 66, "42,126 cells from 11 patients, each sampled", fill=INK2)
text(20, 86, "before (TN) and after (PN) chemotherapy", fill=INK2)

bx, by, bw, bh = 22, 104, 152, 196
rect(bx, by, bw, bh, "#9A9A9A", dash="5 4")
text(bx + bw / 2, by + 22, "Patient A, TN", size=14, weight=700, anchor="middle")
rng = random.Random(1000)
counts = {"Malignant": 16, "CAF": 9, "Macrophage": 7, "T cell": 11, "Endothelial": 2}
pts = []
for ct, n in counts.items():
    placed = 0
    while placed < n:
        x = rng.uniform(bx + 14, bx + bw - 14)
        y = rng.uniform(by + 40, by + bh - 12)
        if all((x - px) ** 2 + (y - py) ** 2 > 12.5 ** 2 for px, py, _ in pts):
            pts.append((x, y, ct))
            placed += 1
for x, y, ct in pts:
    add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.6" fill="{COL[ct]}"/>')

profiles = [("Malignant", 128), ("CAF", 198), ("Macrophage", 268)]
for ct, ly in profiles:
    text(240, ly, f"{ct} profile", size=14, fill=INK2)
    base = ly + 34
    add(f'<line x1="240" y1="{base}" x2="354" y2="{base}" stroke="{INK2}" stroke-width="0.8"/>')
    for i in range(16):
        h = rng.uniform(4, 24)
        add(f'<rect x="{240 + i * 7.1:.1f}" y="{base - h:.1f}" width="4.4" height="{h:.1f}" '
            f'fill="{COL[ct]}"/>')
    arrow(bx + bw + 3, by + bh / 2 + 4, 233, base - 12)

# dot key
kx, ky = 22, 326
for row in (["Malignant", "CAF", "Macrophage"], ["T cell", "Endothelial"]):
    x = kx
    for ct in row:
        add(f'<circle cx="{x + 5}" cy="{ky - 4.5}" r="4.6" fill="{COL[ct]}"/>')
        text(x + 15, ky, ct, size=13.5, fill=INK2)
        x += 15 + len(ct) * 7.4 + 18
    ky += 20

text(20, 384, "Raw counts are summed within each cell type:", fill=INK)
text(20, 404, "one profile per patient, timepoint and cell type", fill=INK)

rect(20, 424, 350, 178, RULE, fill="#F4F4F6")
text(36, 452, "The patient, not the cell, is the unit", size=16, weight=700)
text(36, 482, "• Keep a profile only if it has at least 20 cells")
text(36, 510, "• Run a test only if each group has at least")
text(48, 530, "3 patients and at least 5 of its genes")
text(48, 550, "are expressed (positive control exempt)")
text(36, 578, "• Otherwise record the test as not estimable")

# ---------------- Column 2: fixed order ----------------
text(410, 38, "2  Tests read in a fixed order", size=19, weight=700)
arrow(370, 132, 406, 132)

rect(410, 60, 380, 150, GATE, fill=GATE_BG, sw=2)
text(428, 88, "Gate: positive control", size=16.5, weight=700)
text(428, 114, "Stress genes FOS, JUN and NR4A1")
text(428, 136, "Malignant cells, after v before chemotherapy")
rich(428, 158, [("Paired within patients: ", ""), ("~ patient + timepoint", "m")])
text(428, 180, "Passes if fry p < 0.05, upward")

arrow(520, 210, 520, 316)
text(532, 268, "pass", size=14, fill=INK2, style="italic")
arrow(700, 210, 700, 236)
rect(610, 240, 180, 56, SEC, fill="#FFFFFF", rx=8)
text(700, 263, "If it fails: stop and", size=14, fill=INK2, anchor="middle")
text(700, 283, "check the pipeline", size=14, fill=INK2, anchor="middle")

rect(410, 320, 380, 310, PRIM, fill=PRIM_BG, sw=2)
text(428, 348, "Primary tests", size=16.5, weight=700)
for x0, colour, lines in [
    (424, COL["CAF"], ["P1", "Collagen remodelling", "10 genes", "Cheon et al. (2014)", "in CAFs"]),
    (608, COL["Malignant"], ["P2", "Intrinsic resistance", "14 genes", "curated from literature", "in malignant cells"]),
]:
    rect(x0, 360, 168, 120, colour, fill="#FFFFFF", sw=2, rx=8)
    cx = x0 + 84
    text(cx, 384, lines[0], size=16, weight=700, anchor="middle", fill=colour)
    text(cx, 406, lines[1], size=15, anchor="middle")
    text(cx, 426, lines[2], size=14, anchor="middle", fill=INK2)
    text(cx, 444, lines[3], size=14, anchor="middle", fill=INK2)
    text(cx, 468, lines[4], size=15, weight=700, anchor="middle", fill=colour)
rich(428, 510, [("Treatment-naive samples; model ", ""), ("~ group", "m")])
text(428, 532, "Resistant (PFI under 183 days) v sensitive")
text(428, 554, "Expected: higher in resistant patients")
text(428, 586, "Holm correction across the 2 tests. Positive", weight=400)
text(428, 608, "only if adjusted p < 0.05 in the expected direction")

# ---------------- Column 3: exploratory ----------------
text(830, 38, "3  Then, exploratory checks", size=19, weight=700)
arrow(792, 352, 826, 352)

rect(830, 60, 350, 320, SEC, fill=SEC_BG)
text(846, 88, "Secondary tests", size=16.5, weight=700)
text(846, 108, "Benjamini-Hochberg within each family", size=13.5, fill=INK2)
items = [
    (140, "S1", ["P1 and P2 with CRS groups (1 v 2–3)"]),
    (172, "S2", ["P2 in cells both the authors and", "inferCNV call malignant"]),
    (224, "S3", ["Drug-efflux and extrinsic sets in", "malignant cells, CAFs and macrophages"]),
    (276, "S4", ["Resistance × treatment change", "(paired, patients with both samples)"]),
    (328, "S5", ["Gene by gene in each cell type;", "not claimed as findings"]),
]
for y, lab, lines in items:
    text(846, y, lab, weight=700)
    for i, ln in enumerate(lines):
        text(880, y + i * 20, ln)

rect(830, 400, 350, 230, SEC, fill="#FFFFFF", dash="6 4")
text(846, 428, "Sensitivity checks", size=16.5, weight=700)
text(846, 448, "Not adjusted; does the answer change?", size=13.5, fill=INK2)
text(846, 478, "• Positive control without the two pairs")
text(858, 498, "whose freezing differed")
text(846, 528, "• Before v after tests in the five")
text(858, 548, "site-matched patients (direction only)")
text(846, 578, "• P1 and P2 with baseline site")
text(858, 598, "as a covariate")

# ---------------- Bottom band ----------------
add(f'<rect x="20" y="652" width="1160" height="88" rx="8" fill="#EFEFF3"/>')
rich(36, 680, [("Every test: ", "b"),
               ("edgeR filterByExpr → TMM normalisation → voom → limma → fry (rotation gene-set test), "
                "on summed raw counts", "")])
rich(36, 704, [("Fixed in advance: ", "b"),
               ("all tests, minimums and corrections were set in the analysis plan (v1.1, 23 September 2026) "
                "before any comparison was run;", "")])
text(36, 724, "later changes are dated in the deviations log.")

add("</svg>")
open(OUT, "w", encoding="utf-8").write("\n".join(out))
print("wrote", OUT)

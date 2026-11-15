"""Read the data points of Fig. 1e and 1f out of the article PDF (vector graphics) and compare them
with columns N, O, P, Q of the Source Data sheet.

Optional: needs PyMuPDF (pip install pymupdf) and sources/10.1038--s41467-022-33986-3.pdf.
The y axis is calibrated from the positions of the tick-label digits (label centre = tick), so
absolute values carry an uncertainty of a few tenths of a unit; differences between dots do not.
Blue squares are the control cells, red circles the Stx2 KD cells (page 2 of the PDF).
"""
import csv
from pathlib import Path

import fitz
import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s41467-022-33986-3.pdf"
CSV = HERE / "Nature-Communications-2022-PMC9622911-10.1038--s41467-022-33986-3-stx2-flipping-fusion-events.csv"

# y centres (PDF points) of the tick-label digits, read from the glyph boxes drawn at the axes
PANELS = {
    "e": dict(region=fitz.Rect(330, 160, 390, 235), ticks=[(35, 166.9), (30, 178.25), (25, 189.7), (20, 201.1), (15, 212.5), (10, 223.9)],
              ctrl="N", kd="O"),
    "f": dict(region=fitz.Rect(425, 160, 470, 235), ticks=[(120, 166.95), (100, 181.2), (80, 195.4), (60, 209.65), (40, 223.9)],
              ctrl="P", kd="Q"),
}


def published():
    rows = list(csv.DictReader(open(CSV, newline="", encoding="utf-8")))
    out = {}
    for h in rows[0]:
        if h.split(" ")[0] in "NOPQ" and len(h.split(" ")[0]) == 1 and h != "sheet_row":
            out[h.split(" ")[0]] = np.array(sorted(float(r[h]) for r in rows if r[h] != ""))
    return out


def markers(drawings, rect):
    sq, ci = [], []
    for d in drawings:
        r = d["rect"]
        if not r.intersects(rect) or not d.get("fill"):
            continue
        f = d["fill"]
        if d["type"] == "f" and abs(f[2] - 0.698) < 0.01 and 2.5 < r.width < 3.2 and r.height < 3.2:
            sq.append((r.y0 + r.y1) / 2)
        if d["type"] == "fs" and abs(f[0] - 1) < 0.01 and abs(f[1] - 0.25) < 0.01 and r.width < 3.2:
            ci.append((r.y0 + r.y1) / 2)
    return sq, ci


def main():
    page = fitz.open(PDF)[1]
    drawings = page.get_drawings()
    pub = published()
    for name, p in PANELS.items():
        ys = np.array([y for _, y in p["ticks"]])
        vs = np.array([v for v, _ in p["ticks"]])
        coef = np.polyfit(ys, vs, 1)
        sq, ci = markers(drawings, p["region"])
        both = []
        for label, ycs, col in (("control", sq, p["ctrl"]), ("Stx2 KD", ci, p["kd"])):
            dots = np.sort(np.polyval(coef, ycs))
            both.append((dots, pub[col]))
            sheet = pub[col]
            print(f"\nFig. 1{name}, {label}: {len(dots)} dots in the figure, {len(sheet)} values in sheet column {col}")
            print("  figure dots (sorted):", " ".join(f"{v:.1f}" for v in dots))
            print("  column", col, "(sorted):  ", " ".join(f"{v:.2f}" for v in sheet))
            if len(dots) == len(sheet):
                d = dots - sheet
                print("  figure - sheet, sorted pairs:", " ".join(f"{v:+.2f}" for v in d))
                print(f"  mean figure {dots.mean():.2f}, mean sheet {sheet.mean():.2f}; sd figure {dots.std(ddof=1):.2f}, sd sheet {sheet.std(ddof=1):.2f}")
        (d1, s1), (d2, s2) = both
        print(f"\nFig. 1{name}: two-tailed unpaired t-test p = {stats.ttest_ind(d1, d2).pvalue:.2g} on the figure's dots, "
              f"{stats.ttest_ind(s1, s2).pvalue:.2g} on the sheet columns {p['ctrl']} and {p['kd']}")


if __name__ == "__main__":
    main()

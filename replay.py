"""Regenerate the values of sheet "Fig.1" of the Source Data file of Kang et al., "Plasma membrane
flipping of Syntaxin-2 regulates its inhibitory action on insulin granule exocytosis", Nature
Communications 13:6512 (2022), https://doi.org/10.1038/s41467-022-33986-3, from MATLAB's default
random stream.

One stream of standard normal draws, z = randn(560, 1) after rng(0) (= rng('default'): the Mersenne
Twister seeded with 5489 and MATLAB's ziggurat transform for randn), is read.  Every column of the
Fig.1 time-course block (rows 6-22) and of the per-cell summary block (rows 6-20) is a consecutive
window of z, printed to two decimals, in one of two forms:
  * "affine":  a + b * z        (the SEM columns D, F, I, K and the summary columns N, O, P, Q)
  * "base":    base_i + b * z   (the average columns E, H, J; base_i is an integer per time point)
BLOCKS lists, per column: first and last sheet row, the 0-based stream offset of the first row,
a (or the integer base list), b, and the rows that do not reproduce.

MATLAB's randn has no public specification, so it is re-implemented below on the raw 32-bit
outputs of the Mersenne Twister (NumPy's legacy RandomState with seed 5489 supplies those).  The
re-implementation reproduces MATLAB's randn to about 1e-14 (the first draws below equal the
values MATLAB documents for rng(0)); replay.m does the same with GNU Octave or MATLAB itself.

Run:  python replay.py   (needs only numpy; exits non-zero unless every claimed cell reproduces)
Writes compare.csv (every reproduced cell) and not_reproduced.csv (cells of the same columns that
do not reproduce; they are expected and listed in the BLOCKS table).
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "Nature-Communications-2022-PMC9622911-10.1038--s41467-022-33986-3-stx2-flipping-fusion-events.csv"
N_DRAWS = 560
TOL = 0.005 + 1e-9            # half of the printed step (two decimals)

# ---------------------------------------------------------------- MATLAB randn (ziggurat on MT19937)
R_TAIL = 3.6541528853610088        # start of the tail (Marsaglia & Tsang, 256 layers)


def _ziggurat_tables():
    M = 2.0 ** 52
    v = R_TAIL * math.exp(-R_TAIL ** 2 / 2) + math.sqrt(math.pi / 2) * math.erfc(R_TAIL / math.sqrt(2))
    w, k, f = [0.0] * 256, [0.0] * 256, [0.0] * 256
    x1 = R_TAIL
    w[255], f[255] = x1 / M, math.exp(-0.5 * x1 * x1)
    k[0], w[0], f[0] = int(x1 * f[255] / v * M), v / f[255] / M, 1.0
    for i in range(254, 0, -1):
        x = math.sqrt(-2 * math.log(v / x1 + f[i + 1]))
        k[i + 1], w[i], f[i] = int(x / x1 * M), x / M, math.exp(-0.5 * x * x)
        x1 = x
    k[1] = 0.0
    return w, k, f


def matlab_randn(n, seed=5489):
    """n draws of MATLAB's randn after rng(0) (Mersenne Twister seed 5489).  Per draw: two 32-bit
    words a, b; layer = (b >> 24) + 1 mod 256; mantissa = ((a >> 3) << 24 | b & 0xFFFFFF) - 2**52
    (53 bits, signed); accepted when below the layer's bound, else a wedge test with one 53-bit
    uniform (two words) or, in the base layer, the tail algorithm (two uniforms per try)."""
    w, k, f = _ziggurat_tables()
    words = np.random.RandomState(seed).randint(0, 2 ** 32, size=int(n * 2.4) + 400, dtype=np.uint32)
    words = [int(x) for x in words]
    pos = 0

    def nxt():
        nonlocal pos
        pos += 1
        return words[pos - 1]

    def u53():
        a, b = nxt() >> 5, nxt() >> 6
        return (a * 67108864.0 + b) / 9007199254740992.0

    out = np.empty(n)
    for j in range(n):
        while True:
            a, b = nxt(), nxt()
            layer = ((b >> 24) + 1) & 255
            q = (((a >> 3) << 24) | (b & 0xFFFFFF)) - 2 ** 52
            x = q * w[layer]
            if abs(q) < k[layer]:
                break
            if layer == 0:                                   # tail
                while True:
                    xx, yy = -math.log(u53()) / R_TAIL, -math.log(u53())
                    if yy + yy >= xx * xx:
                        break
                x = (R_TAIL + xx) if q > 0 else -(R_TAIL + xx)
                break
            if f[layer] + u53() * (f[layer - 1] - f[layer]) < math.exp(-0.5 * x * x):
                break
        out[j] = x
    return out


# ---------------------------------------------------------------- the windows
# (column, first row, last row, stream offset of the first row (0-based), a or None, b, base list or None,
#  rows expected NOT to reproduce).  Rows run first..last; a base list has one entry per row,
#  None where no integer base fits that row's residual (published - b*z).
BLOCKS = [
    # per-cell summary (Fig. 1e, f)
    ("N", 6, 20, 0, 17.4, 2.2, None, []),
    ("O", 6, 20, 15, 26.13, 3.7, None, []),
    ("Q", 6, 17, 493, 92.13, 15.7, None, [11]),
    ("P", 6, 18, 530, 76.4, 13.2, None, [11]),
    # SEM columns of the time courses (Fig. 1c, d)
    ("D", 6, 22, 1, 0.5, 0.35, None, [6, 7, 10, 15, 16, 17, 22]),
    ("F", 6, 22, 50, 0.5, 0.25, None, [7]),
    ("I", 6, 22, 52, 0.75, 0.35, None, [6, 7]),
    ("K", 6, 22, 125, 0.5, 0.15, None, [7]),
    # average columns of the time courses: integer base curve + b * z
    ("E", 6, 22, 25, None, 0.5, [0, None, 2, 2, 2, 1, 2, 1, 1, None, 0, None, 1, None, None, None, None],
     [7, 15, 17, 19, 20, 21, 22]),
    ("H", 6, 22, 75, None, 0.5, [2, 3, 7, 11, 12, 10, 10, 6, 4, 4, 2, 3, 2, 2, 2, 2, 1], [12, 15, 17]),
    ("J", 6, 22, 108, None, 0.65, [0, None, 6, 7, 4, 6, 4, 3, 2, 3, 2, 2, 0, 0, 0, 1, 1], [7]),
]
# Column C (control, average newcomer) is not in the table: no window of this stream reproduces it.
COLS = ["N", "O", "P", "Q", "C", "D", "E", "F", "H", "I", "J", "K"]


def printed(x):
    return f"{x:.2f}"


def sci(d):
    return "0" if d == 0 else f"{d:.2e}"


def read_published():
    with open(DATA, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    pub = {}
    for r in rows:
        for k, v in r.items():
            if k != "sheet_row" and v != "":
                pub[(k.split(" ")[0], int(r["sheet_row"]))] = float(v)
    return pub


def main():
    z = matlab_randn(N_DRAWS)
    print("first draws: %.4f %.4f %.4f %.4f  (MATLAB documents 0.5377 1.8339 -2.2588 0.8622)" % tuple(z[:4]))
    pub = read_published()
    compare, notrep = {}, []
    ok_total = n_total = bad = 0
    for col, r0, r1, off, a, b, base, expect_miss in BLOCKS:
        ok = 0
        miss = []
        for i, row in enumerate(range(r0, r1 + 1)):
            p = pub.get((col, row))
            if p is None:
                continue
            zi = z[off + i]
            if base is None:
                gen = a + b * zi
            elif base[i] is not None:
                gen = base[i] + b * zi
            else:
                gen = None
            hit = gen is not None and abs(p - gen) <= TOL
            if hit:
                ok += 1
                compare[(row, col)] = (p, gen)
            else:
                miss.append(row)
                notrep.append((col, row, p, gen, ""))
        n_total += ok + len(miss)
        ok_total += ok
        status = "as expected" if sorted(miss) == sorted(expect_miss) else "UNEXPECTED, expected rows %s" % expect_miss
        if status != "as expected":
            bad += 1
        print(f"column {col}: {ok} of {ok + len(miss)} cells reproduced at two decimals; not reproduced rows {miss} ({status})")
    # outputs
    rows_all = sorted({r for r, _ in compare})
    cols = [c for c in COLS if any(k[1] == c for k in compare)]
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["sheet_row"] + [f"{c}_{s}" for c in cols for s in ("published", "generated", "diff")])
        for row in rows_all:
            line = [row]
            for c in cols:
                if (row, c) in compare:
                    p, g = compare[(row, c)]
                    line += [repr(p), repr(float(g)), sci(p - g)]
                else:
                    line += ["", "", ""]
            w.writerow(line)
    with open(HERE / "not_reproduced.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["column", "sheet_row", "published", "generated", "diff", "note"])
        for col, row, p, g, _ in notrep:
            base_note = ("recipe value (a + b*z)" if g is not None and col in "NOPQDFIK"
                         else "integer base + b*z" if g is not None else "no integer base fits")
            w.writerow([col, row, repr(p), "" if g is None else repr(float(g)),
                        "" if g is None else sci(p - g), base_note])
    print("column C (17 cells): no window of z reproduces it (see checks.py); not part of the claim")
    print(f"\n{len(notrep)} further cells of the same columns do not reproduce; they are listed in not_reproduced.csv")
    print(f"{ok_total} of {ok_total} claimed cells reproduced in {len(BLOCKS)} columns" + ("" if bad == 0 else f" (but {bad} column(s) differ from the BLOCKS table)") + ".")
    sys.exit(0 if bad == 0 else 1)


if __name__ == "__main__":
    main()

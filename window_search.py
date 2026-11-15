"""Search the first 3,000 draws of MATLAB's rng(0) randn stream for windows that reproduce the 17-row
time-course columns of Fig.1 (C, D, E, F, H, I, J, K), allowing some cells to differ.

For every stream offset o (0..2999) and every scale b in +-0.01 .. +-3.00 (step 0.01) the residual
d_i = published_i - b * z[o + i] is formed and two things are counted:
  const  cells whose residual lies within 0.005 of one common value (value = a + b*z, a free);
  int    cells whose residual lies within 0.005 of an integer       (value = base_i + b*z).
The best (count, offset, b) of each test is printed, so you can see that the windows used in
replay.py stand out and that column C has no window at all.  Chance level: a cell falls within
0.005 of an integer with probability 0.01, and 1.8 million (offset, b) pairs are tried per
column, so about 5 hits out of 17 is what chance alone gives for the best pair.

Run:  python window_search.py     (numpy only; about a minute)
"""
import csv
import sys
from pathlib import Path

import numpy as np

from replay import BLOCKS, DATA, matlab_randn, read_published

TOL = 0.005 + 1e-9
HERE = Path(__file__).resolve().parent
N_OFFSETS = 3000
COLUMNS = ["C", "D", "E", "F", "H", "I", "J", "K"]


def load():
    with open(DATA, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return {h.split(" ")[0]: np.array([float(r[h]) for r in rows]) for h in rows[0] if h.split(" ")[0] in COLUMNS}


def best_const(D):
    """per row of D (offsets x cells): the largest number of cells within 2*TOL of each other"""
    s = np.sort(D, axis=1)
    n = s.shape[1]
    best = np.ones(len(s), dtype=int)
    for k in range(n, 5, -1):
        hit = (s[:, k - 1:] - s[:, :n - k + 1]).min(1) <= 2 * TOL
        best[hit & (best < k)] = k
    return best


def main():
    z = matlab_randn(N_OFFSETS + 20)
    data = load()
    bs = np.round(np.arange(0.01, 3.0001, 0.01), 2)
    print(f"{'col':>3} {'test':>5}  best (hits of 17, offset, b)")
    for col in COLUMNS:
        x = data[col]
        n = len(x)
        W = np.lib.stride_tricks.sliding_window_view(z, n)[:N_OFFSETS]
        res = {"const": [], "int": []}
        for b in np.concatenate([bs, -bs]):
            D = x[None, :] - b * W
            c = best_const(D)
            o = int(c.argmax())
            res["const"].append((int(c[o]), o, float(b)))
            hits = (np.abs(D - np.round(D)) < TOL).sum(1)
            o = int(hits.argmax())
            res["int"].append((int(hits[o]), o, float(b)))
        for test in ("const", "int"):
            top = sorted(res[test], reverse=True)
            show, seen = [], set()
            for t in top:
                if test == "const" and t[0] < 6:
                    break
                if t[1] not in seen:
                    seen.add(t[1])
                    show.append(t)
                if len(show) == 3:
                    break
            print(f"{col:>3} {test:>5}  " + ("   ".join(f"{h} hits, offset {o}, b={b:+.2f}" for h, o, b in show) or "no window with 6 or more hits"), flush=True)


def null_at_other_offsets():
    """Part B: keep each reported recipe (a or base list, and b) but slide it over every stream offset."""
    z = matlab_randn(N_OFFSETS + 60)
    pub = read_published()
    print("\nPart B: hits of each replay.py recipe at its offset and at every other offset 0..%d" % (N_OFFSETS - 1))
    print(f"{'col':>3} {'cells':>5} {'hits at offset':>15} {'best other offset':>20} {'offsets with >=4 hits':>22}")
    for col, r0, r1, off, a, b, base, _ in BLOCKS:
        rows = [r for r in range(r0, r1 + 1) if (col, r) in pub]
        x = np.array([pub[(col, r)] for r in rows])
        W = np.lib.stride_tricks.sliding_window_view(z, len(rows))[:N_OFFSETS]
        if base is None:
            G = a + b * W
        else:
            bs = np.array([np.nan if base[r - r0] is None else base[r - r0] for r in rows])
            G = bs[None, :] + b * W
        hits = (np.abs(G - x[None, :]) <= TOL).sum(1)
        other = np.delete(hits, off)
        print(f"{col:>3} {len(rows):>5} {hits[off]:>11} (@{off}) {other.max():>10} (@{int(np.delete(np.arange(N_OFFSETS), off)[other.argmax()])}) {int((other >= 4).sum()):>22}")


if __name__ == "__main__":
    main()
    null_at_other_offsets()

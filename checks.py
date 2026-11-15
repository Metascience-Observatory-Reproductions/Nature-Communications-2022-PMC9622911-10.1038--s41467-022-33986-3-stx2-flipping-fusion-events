"""Consistency checks on sheet "Fig.1" of the Source Data file that need no random-number generator.

Run:  python checks.py     (numpy and scipy; reads the CSVs in this folder, and not_reproduced.csv written by replay.py)
"""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
NAME = "Nature-Communications-2022-PMC9622911-10.1038--s41467-022-33986-3-stx2-flipping-fusion-events"


def load():
    rows = list(csv.DictReader(open(HERE / f"{NAME}.csv", newline="", encoding="utf-8")))
    cols = {}
    for h in rows[0]:
        if h != "sheet_row":
            cols[h.split(" ")[0]] = (h, [(int(r["sheet_row"]), r[h]) for r in rows if r[h] != ""])
    return cols


def vals(cols, c):
    return np.array([float(v) for _, v in cols[c][1]])


def main():
    cols = load()
    print("1. Transcription of sheet 'Fig.1' (rows 6-22 and the summary block)")
    for c, (h, v) in cols.items():
        txt = [t for _, t in v]
        dec = {len(t.split(".")[1]) if "." in t else 0 for t in txt}
        print(f"   {h}: {len(v)} values (rows {v[0][0]}-{v[-1][0]}), decimals used {sorted(dec)}")
    same_axes = vals(cols, "B").tolist() == vals(cols, "G").tolist() == list(range(-1, 16))
    print(f"   both time axes run -1..15 min in 1-min steps: {same_axes}")
    kit = HERE / "rngdetect_replay_kit" / "published_values.csv"
    if kit.exists():
        pub = {(c, r): float(t) for c, (_, v) in cols.items() for r, t in v}
        n = bad = 0
        for r in csv.DictReader(open(kit, newline="", encoding="utf-8")):
            col, row = r["location"].split("] ")[1][0], int(r["location"].split("] ")[1][1:])
            n += 1
            bad += abs(pub[(col, row)] - float(r["published"])) > 1e-12
        print(f"   the replay kit's published values equal this transcription: {n - bad} of {n}")

    print("\n2. Statistics of the per-cell summary (Fig. 1e, f), recomputed from columns N, O, P, Q")
    g = {c: vals(cols, c) for c in "NOPQ"}
    for c, label in (("N", "predocked ctrl"), ("O", "predocked Stx2 KD"), ("P", "newcomer ctrl"), ("Q", "newcomer Stx2 KD")):
        print(f"   {c} {label}: n = {len(g[c])}, mean {g[c].mean():.2f}, sd {g[c].std(ddof=1):.2f}")
    e = stats.ttest_ind(g["N"], g["O"])
    f = stats.ttest_ind(g["P"], g["Q"])
    print(f"   Fig. 1e, two-tailed unpaired t-test N vs O: t = {e.statistic:.2f}, p = {e.pvalue:.2g}  (legend panel: p<0.001)")
    print(f"   Fig. 1f, two-tailed unpaired t-test P vs Q: t = {f.statistic:.2f}, p = {f.pvalue:.4f}  (legend panel: p=0.0048)")
    print("   group sizes 15, 15, 13, 12; the legend says 'n = 10 cells for Control and Stx2-KD' for the images and"
          " 'Data obtained from 5 pancreatic islets donors' for the counts")

    print("\n3. Time courses (Fig. 1c, d) against the summary (Fig. 1e, f: 'calculated from (c, d)')")
    for tc, sm, lab in (("E", "N", "predocked ctrl"), ("J", "O", "predocked Stx2 KD"), ("C", "P", "newcomer ctrl"), ("H", "Q", "newcomer Stx2 KD")):
        t = vals(cols, tc)
        print(f"   {lab}: sum of the 17 per-minute averages {t.sum():.2f}, sum of minutes 0..15 {t[1:].sum():.2f}; "
              f"mean of the per-cell summary {g[sm].mean():.2f}")

    print("\n4. SEM columns next to their averages")
    for avg, sem, lab in (("C", "D", "control newcomer"), ("E", "F", "control predocked"), ("H", "I", "Stx2KD newcomer"), ("J", "K", "Stx2KD predocked")):
        a, s = vals(cols, avg), vals(cols, sem)
        print(f"   {lab}: SEM range {s.min():.2f}-{s.max():.2f}; rows where SEM >= average: {int((s >= a).sum())} of {len(a)}; "
              f"SEM / average correlation {np.corrcoef(a, s)[0, 1]:+.2f}")

    print("\n5. Which rows of the time-course columns do not reproduce (from not_reproduced.csv)")
    nr = HERE / "not_reproduced.csv"
    if nr.exists():
        by_row = defaultdict(list)
        for r in csv.DictReader(open(nr, newline="", encoding="utf-8")):
            if r["column"] in "DEFHIJK":
                by_row[int(r["sheet_row"])].append(r["column"])
        for row in sorted(by_row):
            print(f"   row {row} (t = {row - 7} min): {', '.join(by_row[row])}")
        print(f"   row 7 (t = 0 min) differs in {len(by_row[7])} of the 7 time-course columns that have a recipe (all but H); "
              f"no other row differs in more than {max(len(v) for k, v in by_row.items() if k != 7)} of them")
    else:
        print("   run replay.py first")

    print("\n6. Single-granule diffusion columns S, T (fig1_logD_S_T.csv)")
    S, T = [], []
    for r in csv.DictReader(open(HERE / "fig1_logD_S_T.csv", newline="", encoding="utf-8")):
        h = list(r)
        if r[h[1]]:
            S.append(float(r[h[1]]))
        if r[h[2]]:
            T.append(float(r[h[2]]))
    for lab, x in (("S Ctrl", S), ("T Stx2kd", T)):
        x = np.array(x)
        print(f"   {lab}: {len(x)} values, mean {x.mean():.2f}, sd {x.std(ddof=1):.2f}, min {x.min():.2f}, max {x.max():.2f}")

    print("\n7. Chance level of the integer-base windows (E, H, J)")
    print("   A published value lies within 0.005 of an integer with probability 0.01 if it is unrelated to the draws.")
    for col, hits in (("E", 10), ("H", 14), ("J", 16)):
        p = float(stats.binom.sf(hits - 1, 17, 0.01))
        print(f"   column {col}: {hits} of 17 residuals within 0.005 of an integer (count from replay.py): P(>= {hits} of 17) = {p:.1e} "
              f"for one offset and scale; about 1.8e6 offset/scale pairs were searched (window_search.py)")


if __name__ == "__main__":
    main()

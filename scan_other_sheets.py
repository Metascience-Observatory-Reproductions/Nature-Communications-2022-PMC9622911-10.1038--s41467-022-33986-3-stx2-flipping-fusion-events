"""Look for the same kind of windows in every other sheet of the Source Data workbook.

For each run of at least 8 consecutive numeric cells with at least one decimal place (sheet "Fig.1"
is covered by replay.py and window_search.py), in segments of up to 41 cells, and for each offset
0..2999 of MATLAB's rng(0) randn stream, the residual d_i = value_i - b * z[offset + i] is formed
for b = +-step ... +-1.5*sd (step = the printed resolution of the column) and counted three ways:
  int    cells whose residual is within half a printed step of an integer;
  half   the same for multiples of 0.5;
  const  adjacent residuals within one printed step of each other (one common a).
A column is marked << when the best count is at least max(6, 0.4 * n).  Most marks are chance
(the best of ~10^6 trials) or arithmetic sequences (time axes, bin edges); the output is saved as
screen/scan_other_sheets_output.txt and discussed in README.md.

Needs openpyxl and sources/41467_2022_33986_MOESM4_ESM.xlsx.   Run: python scan_other_sheets.py (a few minutes)
"""
from pathlib import Path

import numpy as np
import openpyxl
from openpyxl.utils import get_column_letter as gl

from replay import matlab_randn

HERE = Path(__file__).resolve().parent
XLSX = HERE / "sources" / "41467_2022_33986_MOESM4_ESM.xlsx"


def decimals(vals):
    d = 0
    for t in vals:
        s = repr(float(t))
        if "e" in s:
            d = max(d, 6)
        elif "." in s and s.split(".")[1] != "0":
            d = max(d, len(s.split(".")[1]))
    return d


def main():
    z = matlab_randn(3000)
    wb = openpyxl.load_workbook(XLSX, data_only=True)
    for ws in wb:
        if ws.title == "Fig.1":
            continue
        for col in ws.iter_cols():
            vals = [(c.row, c.value) for c in col if isinstance(c.value, (int, float)) and not isinstance(c.value, bool)]
            if len(vals) < 8:
                continue
            cl = gl(col[0].column)
            runs, cur = [], [vals[0]]
            for a in vals[1:]:
                if a[0] == cur[-1][0] + 1:
                    cur.append(a)
                else:
                    runs.append(cur)
                    cur = [a]
            runs.append(cur)
            for run in runs:
                for ch in range(0, len(run), 30):
                    seg = run[ch:ch + 41]
                    if len(seg) < 8:
                        continue
                    x = np.array([t for _, t in seg], float)
                    n = len(x)
                    d = decimals(x)
                    if d == 0:
                        continue
                    step = 10.0 ** -d
                    tol = 0.5 * step + 1e-9
                    sd = x.std() or 1.0
                    W = np.lib.stride_tricks.sliding_window_view(z, n)
                    bs = np.arange(step, 1.5 * sd + step, step)
                    if len(bs) > 600:
                        bs = np.round(np.arange(sd * 0.02, 1.5 * sd, sd * 0.005) / step) * step
                    best = []
                    for q, name in ((1.0, "int"), (0.5, "half"), (None, "const")):
                        out = (0, 0, 0.0)
                        for b in np.concatenate([bs, -bs]):
                            D = x[None, :] - b * W
                            if q is None:
                                ok = (np.abs(np.diff(D, axis=1)) < 2 * tol).sum(1)
                            else:
                                Q = D / q
                                ok = (np.abs(Q - np.round(Q)) * q < tol).sum(1)
                            o = int(ok.argmax())
                            if ok[o] > out[0]:
                                out = (int(ok[o]), o, round(float(b), 4))
                        best.append((name,) + out)
                    flag = any(c >= max(6, 0.4 * n) for _, c, _, _ in best)
                    print(ws.title, cl, "rows", seg[0][0], seg[-1][0], "n", n, "dec", d, best, "<<<" if flag else "", flush=True)


if __name__ == "__main__":
    main()

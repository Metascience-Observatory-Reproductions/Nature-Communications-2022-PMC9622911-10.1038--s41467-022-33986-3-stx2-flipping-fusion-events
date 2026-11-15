"""Transcribe sheet "Fig.1" of the Source Data workbook (MOESM4) into CSV.

Needs openpyxl and sources/41467_2022_33986_MOESM4_ESM.xlsx (not committed; see README).
Writes the two CSVs that replay.py and checks.py read, so you only need to run this to audit
the transcription.  Values are written exactly as stored in the workbook (Python repr of the
cell value); empty cells stay empty.
"""
import csv
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
XLSX = HERE / "sources" / "41467_2022_33986_MOESM4_ESM.xlsx"
NAME = "Nature-Communications-2022-PMC9622911-10.1038--s41467-022-33986-3-stx2-flipping-fusion-events"

# sheet column -> header used in the CSV: the sheet's own labels (row 4 group, row 5 label)
BLOCK = [
    ("B", "B time point (min) [control]"),
    ("C", "C control: avg newcomer"),
    ("D", "D control: SEM (after avg newcomer)"),
    ("E", "E control: avg predocked"),
    ("F", "F control: SEM (after avg predocked)"),
    ("G", "G time point (min) [Stx2KD]"),
    ("H", "H Stx2KD: avg newcomer"),
    ("I", "I Stx2KD: SEM (after avg newcomer)"),
    ("J", "J Stx2KD: avg predocked"),
    ("K", "K Stx2KD: SEM (after avg predocked)"),
    ("N", "N summary predocked: ctrl"),
    ("O", "O summary predocked: stx2kd"),
    ("P", "P summary newcomer: ctrl"),
    ("Q", "Q summary newcomer: stx2kd"),
]


def cell(ws, ref):
    v = ws[ref].value
    return "" if v is None else repr(v) if isinstance(v, float) else str(v)


def main():
    ws = openpyxl.load_workbook(XLSX, data_only=True)["Fig.1"]
    with open(HERE / f"{NAME}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["sheet_row"] + [h for _, h in BLOCK])
        for r in range(6, 23):
            w.writerow([r] + [cell(ws, f"{c}{r}") for c, _ in BLOCK])
    with open(HERE / "fig1_logD_S_T.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["sheet_row", "S granule diffusion coefficient D (logD): Ctrl", "T granule diffusion coefficient D (logD): Stx2kd"])
        for r in range(5, ws.max_row + 1):
            s, t = cell(ws, f"S{r}"), cell(ws, f"T{r}")
            if s or t:
                w.writerow([r, s, t])


if __name__ == "__main__":
    main()

"""Build the two published-vs-generated HTML tables of README.md from compare.csv, not_reproduced.csv and the
transcribed CSV.  Run after replay.py:  python readme_tables.py   (replaces the <!-- TABLE1 --> and <!-- TABLE2 -->
blocks of README.md; with --print it only prints them)."""
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAME = "Nature-Communications-2022-PMC9622911-10.1038--s41467-022-33986-3-stx2-flipping-fusion-events"


def read(path):
    return list(csv.DictReader(open(HERE / path, newline="", encoding="utf-8")))


def tables():
    pubrows = {int(r["sheet_row"]): r for r in read(f"{NAME}.csv")}
    heads = {h.split(" ")[0]: h for h in next(iter(pubrows.values())) if h != "sheet_row"}
    comp = {int(r["sheet_row"]): r for r in read("compare.csv")}
    notrep = {(r["column"], int(r["sheet_row"])): r for r in read("not_reproduced.csv")}

    def cells(col, row):
        p = pubrows[row][heads[col]]
        if p == "":
            return "", ""
        c = comp.get(row, {})
        if c.get(f"{col}_generated", ""):
            return p, f"{float(c[f'{col}_generated']):.2f}"
        n = notrep.get((col, row))
        if n and n["generated"]:
            return f"<i>{p}</i>", f"<i>({float(n['generated']):.2f})</i>"
        return f"<i>{p}</i>", "&mdash;"

    def table(groups, rows, rowlabel):
        h1 = "<tr><th rowspan=\"3\">sheet row</th>" + (f"<th rowspan=\"3\">{rowlabel}</th>" if rowlabel else "")
        h2 = "<tr>"
        h3 = "<tr>"
        for gname, cols in groups:
            h1 += f"<th colspan=\"{2 * len(cols)}\">{gname}</th>"
            for col, lab in cols:
                h2 += f"<th colspan=\"2\">{lab}</th>"
                h3 += "<th>published</th><th>generated</th>"
        out = ["<table>", h1 + "</tr>", h2 + "</tr>", h3 + "</tr>"]
        for row in rows:
            line = f"<tr><td>{row}</td>" + (f"<td>{row - 7}</td>" if rowlabel else "")
            for _, cols in groups:
                for col, _ in cols:
                    p, g = cells(col, row)
                    line += f"<td>{p}</td><td>{g}</td>"
            out.append(line + "</tr>")
        out.append("</table>")
        return "\n".join(out)

    t1 = table([("control (Fig. 1c)", [("D", "D: SEM, newcomer"), ("E", "E: avg predocked"), ("F", "F: SEM, predocked")]),
                ("Stx2KD (Fig. 1d)", [("H", "H: avg newcomer"), ("I", "I: SEM, newcomer"), ("J", "J: avg predocked"), ("K", "K: SEM, predocked")])],
               range(6, 23), "time (min)")
    t2 = table([("predocked (Fig. 1e)", [("N", "N: ctrl"), ("O", "O: stx2kd")]), ("newcomer (Fig. 1f)", [("P", "P: ctrl"), ("Q", "Q: stx2kd")])],
               range(6, 21), "")
    return t1, t2


def main():
    t1, t2 = tables()
    if "--print" in sys.argv:
        print(t1, "\n", t2)
        return
    rp = HERE / "README.md"
    s = rp.read_text(encoding="utf-8")
    for tag, t in (("TABLE1", t1), ("TABLE2", t2)):
        s = re.sub(rf"<!-- {tag} -->.*?<!-- /{tag} -->", lambda m: f"<!-- {tag} -->\n{t}\n<!-- /{tag} -->", s, flags=re.S)
    rp.write_text(s, encoding="utf-8")


if __name__ == "__main__":
    main()

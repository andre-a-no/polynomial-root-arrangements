"""Generate the manuscript's two-column ledger. Write LaTeX to stdout."""
import csv
from itertools import zip_longest
from pathlib import Path


def cells(row):
    if row is None:
        return " & & & "
    return " & ".join(row[k] for k in ("stage", "new_pairs", "excluded_pairs", "open_pairs"))


if __name__ == "__main__":
    with Path(__file__).with_name("ledger.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    print(r"""\begin{center}\small
\begin{tabular}{rrrr@{\hspace{3em}}rrrr}
\toprule
Stage & $W$ & $E$ & $U$ & Stage & $W$ & $E$ & $U$\\
\midrule""")
    for a, b in zip_longest(rows[:43], rows[43:]):
        print(cells(a), "&", cells(b), r"\\")
    print(r"""\bottomrule
\end{tabular}
\end{center}""")

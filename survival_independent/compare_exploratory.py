#!/usr/bin/env python3
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
COLUMNS = ["cohort", "n", "events", "t1", "t2", "t3", "loglik_linear", "loglik_spline", "lr_chisq", "p",
           "loghr_p10", "se_p10", "loghr_p90", "se_p90"]


def differs(a, b):
    a, b = float(a), float(b)
    if a == b:
        return False
    scale = max(abs(a), abs(b))
    return abs(a - b) > 5e-5 * scale


def main():
    args = sys.argv[1:]
    f_main = Path(args[0]) if len(args) > 0 else ROOT / "results/survival/exploratory_nonlinearity.csv"
    f_ind = Path(args[1]) if len(args) > 1 else ROOT / "results/survival_independent/exploratory_nonlinearity.csv"
    a, b = pd.read_csv(f_main), pd.read_csv(f_ind)
    n = 0
    if list(a.columns) != COLUMNS or list(b.columns) != COLUMNS:
        print("columns differ from the specification:", list(a.columns), list(b.columns)); n += 1
    if sorted(a["cohort"]) != sorted(b["cohort"]):
        print("cohorts differ:", sorted(a["cohort"]), sorted(b["cohort"])); n += 1
    else:
        a, b = a.set_index("cohort").sort_index(), b.set_index("cohort").sort_index()
        compared = 0
        for co in a.index:
            for c in COLUMNS[1:]:
                compared += 1
                if differs(a.loc[co, c], b.loc[co, c]):
                    print(f"{co} {c}: main {a.loc[co, c]!r} independent {b.loc[co, c]!r}"); n += 1
        print(f"values compared: {compared}")
    print(f"DISCORDANCES: {n}")
    return 0 if n == 0 else 1


if __name__ == "__main__":
    sys.exit(main())

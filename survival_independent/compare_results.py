#!/usr/bin/env python3

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_MAIN = ROOT / "results" / "survival" / "results_main.csv"
DEFAULT_INDEPENDENT = ROOT / "results" / "survival_independent" / "results_independent.csv"
KEY = ["question", "item", "cohort", "term"]
VALUES = ["loghr", "se", "lo", "hi", "p"]


def differs(a, b):
    a_missing, b_missing = pd.isna(a), pd.isna(b)
    if a_missing or b_missing:
        return a_missing != b_missing
    a, b = float(a), float(b)
    if f"{a:.3e}" == f"{b:.3e}":
        return False
    return abs(a - b) > 1e-6 * max(abs(a), abs(b))


def read(path):
    d = pd.read_csv(path, dtype={k: str for k in KEY}, keep_default_na=False,
                    na_values={v: [""] for v in VALUES})
    missing = [c for c in KEY + VALUES if c not in d.columns]
    if missing:
        raise SystemExit(f"{path} lacks columns {missing}")
    return d


def compare(main_path, indep_path):
    main, indep = read(main_path), read(indep_path)
    n = 0
    for name, d in (("main", main), ("independent", indep)):
        dup = d[d.duplicated(KEY, keep=False)]
        for _, r in dup.iterrows():
            print(f"DUPLICATED KEY in {name}: {tuple(r[KEY])}")
            n += 1
    m = main.drop_duplicates(KEY).merge(indep.drop_duplicates(KEY), on=KEY, how="outer",
                                        suffixes=("_main", "_indep"), indicator=True)
    for _, r in m.iterrows():
        key = tuple(r[KEY])
        if r["_merge"] == "left_only":
            print(f"ONLY IN MAIN: {key}")
            n += 1
        elif r["_merge"] == "right_only":
            print(f"ONLY IN INDEPENDENT: {key}")
            n += 1
        else:
            bad = [f"{v}: main {r[v + '_main']} vs independent {r[v + '_indep']}"
                   for v in VALUES if differs(r[v + "_main"], r[v + "_indep"])]
            if bad:
                print(f"DIFFERENT: {key}: " + "; ".join(bad))
                n += 1
    print(f"DISCORDANCES: {n}")
    return n


def main():
    args = sys.argv[1:]
    if len(args) not in (0, 2):
        raise SystemExit("usage: compare_results.py [main.csv independent.csv]")
    main_path, indep_path = (args if args else (DEFAULT_MAIN, DEFAULT_INDEPENDENT))
    for p in (main_path, indep_path):
        if not Path(p).exists():
            raise SystemExit(f"missing results file: {p}")
    return 0 if compare(main_path, indep_path) == 0 else 1


if __name__ == "__main__":
    sys.exit(main())

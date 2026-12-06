#!/usr/bin/env python3

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import survival_independent as si

DEFAULT_OUT = HERE.parent / "results" / "survival_independent" / "exploratory_nonlinearity.csv"
ZS0 = "z_" + si.S0_VAR
COLUMNS = ["cohort", "n", "events", "t1", "t2", "t3", "loglik_linear", "loglik_spline",
           "lr_chisq", "p", "loghr_p10", "se_p10", "loghr_p90", "se_p90"]


def knots(z):
    t = np.percentile(np.asarray(z, dtype=float), [10.0, 50.0, 90.0])
    if not (t[0] < t[1] < t[2]):
        raise RuntimeError("knots are not strictly increasing")
    return t


def spline_basis(z, t):
    z = np.asarray(z, dtype=float)
    t1, t2, t3 = t

    def pos3(u):
        return np.where(u > 0, u, 0.0) ** 3

    x2 = (pos3(z - t1)
          - pos3(z - t2) * (t3 - t1) / (t3 - t2)
          + pos3(z - t3) * (t2 - t1) / (t3 - t2)) / (t3 - t1) ** 2
    return np.column_stack([z, x2])


def contrast(beta2, V2, t, z_at, z_ref):
    c = spline_basis([z_at], t)[0] - spline_basis([z_ref], t)[0]
    return float(c @ beta2), float(np.sqrt(c @ V2 @ c))


def s0_cohort(data_root, cohort):
    paths = si.input_paths(Path(data_root), cohort)
    for key in ("exposure", "outcome"):
        if not paths[key].exists():
            si.refuse(f"missing input file {paths[key]}")
    d, _ = si.load_cohort(paths, cohort)
    return si.complete(d, [ZS0] + si.C3).reset_index(drop=True)


def analyse(d, cohort):
    time = d["time"].to_numpy(float)
    event = d["event"].to_numpy(float)
    z = d[ZS0].to_numpy(float)
    C = d[si.C3].to_numpy(float)
    t = knots(z)

    b_lin, V_lin, ll_lin = si.fit_cox(time, event, np.column_stack([z, C]))
    B = spline_basis(z, t)
    b_spl, V_spl, ll_spl = si.fit_cox(time, event, np.column_stack([B, C]))

    lr = 2.0 * (ll_spl - ll_lin)
    p = float(stats.chi2.sf(lr, 1)) if lr > 0 else 1.0
    beta2, V2 = b_spl[:2], V_spl[:2, :2]
    lh10, se10 = contrast(beta2, V2, t, t[0], t[1])
    lh90, se90 = contrast(beta2, V2, t, t[2], t[1])

    out = dict(cohort=cohort, n=len(d), events=int(event.sum()), t1=t[0], t2=t[1], t3=t[2],
               loglik_linear=ll_lin, loglik_spline=ll_spl, lr_chisq=lr, p=p,
               loghr_p10=lh10, se_p10=se10, loghr_p90=lh90, se_p90=se90)
    internal = dict(beta_linear=b_lin, cov_linear=V_lin, beta_spline=b_spl, cov_spline=V_spl)
    return out, internal


def run(data_root, out_path, cohorts=si.COHORTS):
    rows = []
    for k in cohorts:
        r, _ = analyse(s0_cohort(data_root, k), k)
        rows.append(r)
    res = pd.DataFrame(rows, columns=COLUMNS)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(out_path, index=False, float_format="%.10g")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    a = ap.parse_args()
    data_root = Path(os.environ.get("DATA_ROOT", si.DEFAULT_DATA_ROOT)).expanduser()
    res = run(data_root, a.out)
    for r in res.itertuples(index=False):
        print(f"{r.cohort}: n={r.n}, deaths={r.events}, LR chi2={r.lr_chisq:.4f}, P={r.p:.4g}; "
              f"HR p10 vs median {np.exp(r.loghr_p10):.3f} "
              f"({np.exp(r.loghr_p10 - si.Z975 * r.se_p10):.3f}-"
              f"{np.exp(r.loghr_p10 + si.Z975 * r.se_p10):.3f}), "
              f"HR p90 vs median {np.exp(r.loghr_p90):.3f} "
              f"({np.exp(r.loghr_p90 - si.Z975 * r.se_p90):.3f}-"
              f"{np.exp(r.loghr_p90 + si.Z975 * r.se_p90):.3f})")
    print(f"{len(res)} rows written to {a.out}")


if __name__ == "__main__":
    sys.exit(main())

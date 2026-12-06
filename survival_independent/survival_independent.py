#!/usr/bin/env python3

import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DATA_ROOT = ROOT / "data"
DEFAULT_OUT = ROOT / "results" / "survival_independent" / "results_independent.csv"

COHORTS = ("UCSF-PDGM", "UPENN-GBM")
SHORT = {"UCSF-PDGM": "UCSF", "UPENN-GBM": "UPENN"}
N_PERM = 1000
N_REP = 20
N_FOLD = 5
MAX_WORKERS = 4
PH_CUT_DAYS = 365.25
Z975 = stats.norm.ppf(0.975)
Z95 = stats.norm.ppf(0.95)
TIE_TOL = 1e-9

RADII = (("r25", "2.5 mm"), ("r50", "5 mm"))
FRAMES = (("reor", "reoriented"), ("noreor", "not reoriented"))
HEMIS = (("contra", "contralateral"), ("bilat", "bilateral"))
EXCLUSIONS = (("primary", "primary population"), ("5mm", "5 mm or more from the lesion"))
VARIANTS = [f"alps_{r}_{f}_{h}" for r, _ in RADII for f, _ in FRAMES for h, _ in HEMIS]
S0_VAR = "alps_r25_reor_contra"
CTRL_VAR = "ctrl_r25_reor_contra"

C1 = ["age", "sex"]
C2 = C1 + ["resection_gtr"]
C3 = C2 + ["core", "edema"]
COVSETS = {"C1": C1, "C2": C2, "C3": C3}

EXPOSURE_COLUMNS = [
    "patient_id", "cohort", "age", "sex", "resection_gtr", "mgmt", "protocol_ok", "processed",
    "tumour_side", "lateral_fraction", "lateralised", "contralateral_core",
    "core_volume_ml", "edema_volume_ml", "enhancing_volume_ml", "whole_volume_ml",
    *VARIANTS,
    "alps_r25_dist_contra", "alps_r25_dist_bilat", "alps_r50_dist_contra", "alps_r50_dist_bilat",
    "ctrl_r25_reor_contra", "ctrl_r25_reor_bilat", "ctrl_r25_dist_contra", "ctrl_r25_dist_bilat",
    "roi_FA", "roi_MD", "valid_pattern", "primary_population",
]

SPECS = [
    dict(radius=r, radius_label=rl, frame=f, frame_label=fl, hemi=h, hemi_label=hl,
         excl=e, excl_label=el, covset=c)
    for r, rl in RADII for f, fl in FRAMES for h, hl in HEMIS for e, el in EXCLUSIONS
    for c in ("C1", "C2", "C3")
]

Q3_PAPERS = [
    dict(item="Hagiwara_UPENN", cohort="UPENN-GBM", var="alps_r25_noreor_contra",
         coding="high_median", covs=["age", "sex", "enhancing_ml"], excl=None,
         published=(0.75, 0.75), published_text="0.75 (0.59-0.97)"),
    dict(item="Hagiwara_UCSF", cohort="UCSF-PDGM", var="alps_r25_noreor_contra",
         coding="high_median", covs=["age", "sex", "enhancing_ml"], excl=None,
         published=(0.67, 0.67), published_text="0.67 (0.48-0.93)"),
    dict(item="Kim_UPENN", cohort="UPENN-GBM", var="alps_r25_noreor_bilat",
         coding="low_mean", covs=["age", "resection_gtr"], excl="no_lesion_in_spheres",
         published=(1.35, 1.35), published_text="1.35 (1.00-1.83)"),
    dict(item="Kim_UCSF", cohort="UCSF-PDGM", var="alps_r25_noreor_bilat",
         coding="low_mean", covs=["age", "resection_gtr"], excl="no_lesion_in_spheres",
         published=(1.62, 1.62), published_text="1.62 (1.01-2.58)"),
    dict(item="Nath_UCSF", cohort="UCSF-PDGM", var="alps_r25_noreor_bilat",
         coding="per_unit", covs=["age", "sex", "resection_gtr"], excl=None,
         published=(0.92, 0.92), published_text="0.92 (0.79-1.07)"),
    dict(item="Christodoulou_UCSF", cohort="UCSF-PDGM", var="alps_r25_noreor_contra",
         coding="per_sd_both", covs=["age", "sex", "mgmt", "resection_gtr", "ln_whole"],
         excl="all_spheres_5mm", published=(0.90, 0.93), published_text="0.90 to 0.93"),
    dict(item="Aygun_UPENN", cohort="UPENN-GBM", var="alps_r25_noreor_contra",
         coding="per_unit", covs=["age", "sex", "core_ml", "resection_gtr"], excl=None,
         published=(0.405, 0.405), published_text="0.405 (0.227-0.725) per 1 unit"),
    dict(item="Aygun_UPENN", cohort="UPENN-GBM", var="alps_r25_noreor_contra",
         coding="per_sd", covs=["age", "sex", "core_ml", "resection_gtr"], excl=None,
         published=(0.758, 0.758), published_text="0.758 (0.634-0.906) per 1 SD"),
]


def refuse(message):
    raise SystemExit(f"REFUSING TO RUN: {message}")


def fit_cox(time, event, X, strata=None, start=None, entry=None):
    model = PHReg(time, X, status=event, strata=strata, entry=entry, ties="efron")
    res = model.fit(start_params=start)
    beta = np.asarray(res.params, dtype=float)
    grad = np.asarray(model.score(beta), dtype=float)
    if not (np.all(np.isfinite(beta)) and np.max(np.abs(grad)) < 1e-6 * max(1.0, event.sum())):
        raise RuntimeError(f"Cox fit did not converge (max |score| = {np.max(np.abs(grad)):.3g})")
    return beta, np.asarray(res.cov_params(), dtype=float), float(model.loglike(beta))


def design(d, index_cols, covs, pooled):
    cols, names = [], []
    for c in index_cols:
        cols.append(d[c].to_numpy(float))
        names.append(c)
    present = [k for k in COHORTS if (d["cohort"] == k).any()]
    for c in covs:
        if pooled:
            for k in present:
                cols.append(d[c].to_numpy(float) * (d["cohort"] == k).to_numpy(float))
                names.append(f"{c}|{k}")
        else:
            cols.append(d[c].to_numpy(float))
            names.append(c)
    return np.column_stack(cols), names


def cox(d, index_cols, covs, pooled, start=None):
    X, names = design(d, index_cols, covs, pooled)
    strata = d["cohort"].to_numpy() if pooled else None
    beta, cov, ll = fit_cox(d["time"].to_numpy(float), d["event"].to_numpy(float), X, strata, start)
    return dict(beta=beta, cov=cov, ll=ll, names=names, X=X, strata=strata,
                n=len(d), events=int(d["event"].sum()))


def coef(fit, name):
    j = fit["names"].index(name)
    return fit["beta"][j], np.sqrt(fit["cov"][j, j])


def complete(d, cols):
    return d[d[cols].notna().all(axis=1)]


def lr_p(lr):
    return float(stats.chi2.sf(max(lr, 0.0), 1))


def row(question, item, cohort, term, n=None, events=None, b=np.nan, se=np.nan, p=None,
        hr=None, extra=""):
    lo = hi = np.nan
    if np.isfinite(b) and np.isfinite(se):
        lo, hi = np.exp(b - Z975 * se), np.exp(b + Z975 * se)
        if p is None:
            p = float(2 * stats.norm.sf(abs(b / se)))
    if hr is None:
        hr = np.exp(b) if np.isfinite(b) else np.nan
    return dict(question=question, item=item, cohort=cohort, term=term,
                n=n if n is not None else np.nan, events=events if events is not None else np.nan,
                loghr=b, se=se, hr=hr, lo=lo, hi=hi, p=np.nan if p is None else p, extra=extra)


def input_paths(data_root, cohort):
    return dict(
        exposure=data_root / cohort / f"exposure_{cohort}.csv",
        outcome=data_root / cohort / "clinical" / "unsealed" / f"outcome_{cohort}.csv",
        permutations=data_root / "shared" / f"permutations_{cohort}.csv",
        folds=data_root / "shared" / f"folds_{cohort}.csv",
    )


def load_cohort(paths, cohort):
    raw = pd.read_csv(paths["exposure"], dtype={"patient_id": str, "cohort": str, "sex": str,
                                                "tumour_side": str, "valid_pattern": str})
    missing_cols = [c for c in EXPOSURE_COLUMNS if c not in raw.columns]
    if missing_cols:
        refuse(f"{paths['exposure']} lacks columns {missing_cols}")
    if raw["patient_id"].duplicated().any():
        refuse(f"{paths['exposure']} has duplicated patient_id")
    if not (raw["cohort"] == cohort).all():
        refuse(f"{paths['exposure']} has rows whose cohort is not {cohort}")

    pp = raw["primary_population"] == 1
    meets = ((raw["protocol_ok"] == 1) & (raw["processed"] == 1) & (raw["lateralised"] == 1)
             & (raw["contralateral_core"] == 0) & raw[S0_VAR].notna()
             & raw[["age", "resection_gtr", "core_volume_ml", "edema_volume_ml"]].notna().all(axis=1)
             & raw["sex"].isin(["M", "F"]))
    if (pp & ~meets).any():
        refuse(f"{cohort}: {int((pp & ~meets).sum())} patients flagged primary_population = 1 "
               "fail its definition (protocol, processing, lateralised, no contralateral core, "
               "valid contralateral index, complete C3 covariates)")

    out = pd.read_csv(paths["outcome"], dtype={"patient_id": str})
    for c in ("patient_id", "time_days", "event"):
        if c not in out.columns:
            refuse(f"{paths['outcome']} lacks column {c}")
    if out["patient_id"].duplicated().any():
        refuse(f"{paths['outcome']} has duplicated patient_id")

    d = raw[pp].copy()
    d = d.merge(out[["patient_id", "time_days", "event"]], on="patient_id", how="left")
    if d["time_days"].isna().any() or not d["event"].isin([0, 1]).all():
        refuse(f"{cohort}: outcome missing or not 0/1 for some primary-population patients")

    d["time"] = d["time_days"].astype(float)
    d["event"] = d["event"].astype(float)
    d["age"] = d["age"] / 10.0
    d["sex"] = d["sex"].map({"M": 1.0, "F": 0.0})
    d["resection_gtr"] = d["resection_gtr"].astype(float)
    d["mgmt"] = d["mgmt"].astype(float)
    d["core"] = np.log2(d["core_volume_ml"] + 1.0)
    d["edema"] = np.log2(d["edema_volume_ml"] + 1.0)
    d["enhancing_ml"] = d["enhancing_volume_ml"].astype(float)
    d["core_ml"] = d["core_volume_ml"].astype(float)
    d["ln_whole"] = np.log(d["whole_volume_ml"].astype(float))

    scale = {}
    for v in VARIANTS + [CTRL_VAR]:
        vals = d[v].dropna()
        mean, sd = vals.mean(), vals.std(ddof=1)
        scale[v] = (mean, sd)
        d["z_" + v] = (d[v] - mean) / sd
    d = d.sort_values("patient_id").reset_index(drop=True)
    return d, scale


def load_permutations(path, d_k, offset, n_perm):
    perm = pd.read_csv(path, dtype=str)
    cols = [f"perm_{b:04d}" for b in range(1, n_perm + 1)]
    if list(perm.columns) != ["patient_id"] + cols:
        refuse(f"{path}: expected columns patient_id, perm_0001 ... perm_{n_perm:04d}")
    ids = d_k["patient_id"].tolist()
    if perm["patient_id"].duplicated().any() or set(perm["patient_id"]) != set(ids):
        refuse(f"{path}: patient_id is not the primary population of the cohort")
    perm = perm.set_index("patient_id").loc[ids].reset_index()
    pos = {pid: offset + i for i, pid in enumerate(ids)}
    pattern = d_k[VARIANTS].notna().to_numpy()
    donors = np.empty((len(ids), n_perm), dtype=np.int64)
    for b, c in enumerate(cols):
        try:
            donors[:, b] = [pos[x] for x in perm[c]]
        except KeyError as err:
            refuse(f"{path}: donor {err} in {c} is not in the primary population")
        if len(np.unique(donors[:, b])) != len(ids):
            refuse(f"{path}: {c} is not a permutation")
        if not (pattern[donors[:, b] - offset] == pattern).all():
            refuse(f"{path}: {c} moves residuals between patients with different existing variants")
    return donors


def load_folds(path, ids, n_rep):
    folds = pd.read_csv(path, dtype={"patient_id": str})
    cols = [f"rep_{r:02d}" for r in range(1, n_rep + 1)]
    if list(folds.columns) != ["patient_id"] + cols:
        refuse(f"{path}: expected columns patient_id, rep_01 ... rep_{n_rep:02d}")
    if folds["patient_id"].duplicated().any() or set(folds["patient_id"]) != set(ids):
        refuse(f"{path}: patient_id is not the set of patients of the S0 model in the cohort")
    f = folds.set_index("patient_id").loc[list(ids), cols].to_numpy()
    if not np.isin(f, np.arange(1, N_FOLD + 1)).all():
        refuse(f"{path}: fold numbers must be 1 to {N_FOLD}")
    return f


def cutoff_search(x, time, event, C, ll0, start_cov):
    lo, hi = np.percentile(x, [20, 80])
    best_lr, best_c, best_fit = -np.inf, np.nan, None
    start = np.r_[0.0, start_cov]
    for c in np.unique(x[(x >= lo) & (x <= hi)]):
        beta, cov, ll = fit_cox(time, event, np.column_stack([(x > c).astype(float), C]),
                                start=start)
        start = beta
        lr = 2.0 * (ll - ll0)
        if lr > best_lr:
            best_lr, best_c, best_fit = lr, c, (beta, cov)
    return best_lr, best_c, best_fit


_STATE = None


def _init_worker(state):
    global _STATE
    _STATE = state


def _permuted_exposure(state, b, v):
    return state["fitted"][v] + state["resid"][v][state["donors"][:, b]]


def _perm_task(b):
    s = _STATE
    zp = {v: _permuted_exposure(s, b, v) for v in VARIANTS}
    logs = []
    for sp in s["specs"]:
        X = np.column_stack([zp[sp["var"]][sp["rows"]], sp["C"]])
        beta, _, _ = fit_cox(sp["time"], sp["event"], X, sp["strata"], start=sp["start"])
        logs.append(beta[0])
    max_lr = {}
    for k, q in s["q4"].items():
        lr, _, _ = cutoff_search(zp[S0_VAR][q["rows"]], q["time"], q["event"], q["C"],
                                 q["ll0"], q["start_cov"])
        max_lr[k] = lr
    return float(np.median(logs)), max_lr


def _cv_task(args):
    k, r = args
    q = _STATE["q4"][k]
    x, folds = q["x"], q["folds"][:, r]
    high = np.zeros(len(x))
    cutoffs = []
    for f in range(1, N_FOLD + 1):
        tr = folds != f
        _, _, ll0 = fit_cox(q["time"][tr], q["event"][tr], q["C"][tr], start=q["start_cov"])
        _, c, _ = cutoff_search(x[tr], q["time"][tr], q["event"][tr], q["C"][tr], ll0,
                                q["start_cov"])
        high[~tr] = (x[~tr] > c).astype(float)
        cutoffs.append(c)
    beta, cov, _ = fit_cox(q["time"], q["event"], np.column_stack([high, q["C"]]),
                           start=np.r_[0.0, q["start_cov"]])
    return k, r, beta[0], np.sqrt(cov[0, 0]), cutoffs


def split_at(d, cut):
    early = d.copy()
    early["entry"] = 0.0
    early["event"] = np.where(d["time"] <= cut, d["event"], 0.0)
    early["time"] = np.minimum(d["time"], cut)
    early["late"] = 0.0
    late = d[d["time"] > cut].copy()
    late["entry"] = cut
    late["late"] = 1.0
    return pd.concat([early, late], ignore_index=True)


def run(data_root, out_path, cohorts=COHORTS, n_perm=N_PERM, n_rep=N_REP, workers=None):
    data_root, out_path = Path(data_root), Path(out_path)
    paths = {k: input_paths(data_root, k) for k in cohorts}
    missing = [str(p) for k in cohorts for p in paths[k].values() if not p.exists()]
    if missing:
        refuse("missing input files (outcome tables and shared random files are required):\n  "
               + "\n  ".join(missing))

    parts, scales = [], {}
    for k in cohorts:
        d_k, scales[k] = load_cohort(paths[k], k)
        parts.append(d_k)
    pp = pd.concat(parts, ignore_index=True)
    offsets = {k: int(np.flatnonzero(pp["cohort"] == k)[0]) for k in cohorts}
    zS0, zCT = "z_" + S0_VAR, "z_" + CTRL_VAR
    rows = []

    s0 = complete(pp, [zS0] + C3)
    f_s0 = cox(s0, [zS0], C3, pooled=True)
    b, se = coef(f_s0, zS0)
    lo95, hi95 = np.exp(b - Z975 * se), np.exp(b + Z975 * se)
    lo90, hi90 = np.exp(b - Z95 * se), np.exp(b + Z95 * se)
    pp_deaths = int(pp["event"].sum())
    if lo95 > 1 or hi95 < 1:
        reading = "association supported, " + ("lower hazard with higher index" if b < 0
                                               else "higher hazard with higher index")
    elif lo90 >= 0.85 and hi90 <= 1.18:
        reading = "consistently null"
    else:
        reading = "inconclusive"
    supported = reading.startswith("association supported") and pp_deaths >= 120
    if pp_deaths < 120:
        reading = "descriptive"
    rows.append(row("Q1", "S0", "pooled", "alps", f_s0["n"], f_s0["events"], b, se,
                    extra=f"reading={reading}; 90% CI {lo90:.4f}-{hi90:.4f}; "
                          f"primary population deaths={pp_deaths}"))
    for k in cohorts:
        f_k = cox(s0[s0["cohort"] == k], [zS0], C3, pooled=False)
        for name in [zS0] + C3:
            b_k, se_k = coef(f_k, name)
            rows.append(row("Q1", "S0", k, "alps" if name == zS0 else name,
                            f_k["n"], f_k["events"], b_k, se_k))

    specs = []
    for i, sp in enumerate(SPECS, start=1):
        var = f"alps_{sp['radius']}_{sp['frame']}_{sp['hemi']}"
        covs = COVSETS[sp["covset"]]
        mask = pp[["z_" + var] + covs].notna().all(axis=1)
        if sp["excl"] == "5mm":
            mask &= pp[f"alps_{sp['radius']}_dist_{sp['hemi']}"] >= 5
        d = pp[mask]
        f = cox(d, ["z_" + var], covs, pooled=True)
        b, se = coef(f, "z_" + var)
        extra = (f"radius={sp['radius_label']}; frame={sp['frame_label']}; "
                 f"hemisphere={sp['hemi_label']}; exclusion={sp['excl_label']}; "
                 f"covariates={sp['covset']}")
        rows.append(row("Q2", f"spec_{i:02d}", "pooled", "alps", f["n"], f["events"], b, se,
                        extra=extra))
        specs.append(dict(var=var, rows=np.flatnonzero(mask.to_numpy()), C=f["X"][:, 1:],
                          time=d["time"].to_numpy(float), event=d["event"].to_numpy(float),
                          strata=f["strata"], start=f["beta"], loghr=b, se=se))
    logs = np.array([s["loghr"] for s in specs])
    T = float(np.median(logs))
    n_excl1 = int(sum((s["loghr"] - Z975 * s["se"] > 0) or (s["loghr"] + Z975 * s["se"] < 0)
                      for s in specs))

    if pp[C3].isna().any().any():
        refuse("the permutation scheme regresses on C3 in the primary population, "
               "but some primary-population patients lack a C3 covariate")
    fitted = {v: np.full(len(pp), np.nan) for v in VARIANTS}
    resid = {v: np.full(len(pp), np.nan) for v in VARIANTS}
    for k in cohorts:
        idx = np.flatnonzero(pp["cohort"] == k)
        Xk = np.column_stack([np.ones(len(idx)), pp.loc[idx, C3].to_numpy(float)])
        for v in VARIANTS:
            y = pp.loc[idx, "z_" + v].to_numpy(float)
            ok = np.isfinite(y)
            coef_ls, *_ = np.linalg.lstsq(Xk[ok], y[ok], rcond=None)
            fitted[v][idx[ok]] = Xk[ok] @ coef_ls
            resid[v][idx[ok]] = y[ok] - fitted[v][idx[ok]]
    donors = np.concatenate([
        load_permutations(paths[k]["permutations"], pp[pp["cohort"] == k], offsets[k], n_perm)
        for k in cohorts])

    q4 = {}
    for k in cohorts:
        dk = s0[s0["cohort"] == k]
        time, event = dk["time"].to_numpy(float), dk["event"].to_numpy(float)
        C = dk[C3].to_numpy(float)
        beta0, _, ll0 = fit_cox(time, event, C)
        x = dk[zS0].to_numpy(float)
        folds = load_folds(paths[k]["folds"], dk["patient_id"].tolist(), n_rep)
        q4[k] = dict(rows=dk.index.to_numpy(), time=time, event=event, C=C, ll0=ll0,
                     start_cov=beta0, x=x, folds=folds, n=len(dk), events=int(event.sum()))

    state = dict(fitted=fitted, resid=resid, donors=donors, q4=q4,
                 specs=[{key: s[key] for key in ("var", "rows", "C", "time", "event",
                                                 "strata", "start")} for s in specs])
    workers = workers or min(MAX_WORKERS, os.cpu_count())
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker,
                             initargs=(state,)) as ex:
        perm_out = list(ex.map(_perm_task, range(n_perm), chunksize=4))
        cv_out = list(ex.map(_cv_task, [(k, r) for k in cohorts for r in range(n_rep)]))

    T_star = np.array([t for t, _ in perm_out])
    tol = TIE_TOL * max(1.0, abs(T))
    ge = int((T_star >= T - tol).sum())
    le = int((T_star <= T + tol).sum())
    p_T = min(1.0, 2.0 * min((1 + ge) / (n_perm + 1), (1 + le) / (n_perm + 1)))
    rows.append(row("Q2", "median", "pooled", "alps", b=T, p=p_T,
                    extra=f"range {logs.min():.6g} to {logs.max():.6g} (log HR); "
                          f"95% CI excludes 1 in {n_excl1} of 48; B={n_perm}; "
                          f"#T*>=T {ge}, #T*<=T {le}"))

    for pa in Q3_PAPERS:
        k = pa["cohort"]
        if k not in cohorts:
            continue
        d = pp[pp["cohort"] == k]
        need = [pa["var"]] + pa["covs"]
        if pa["excl"] == "no_lesion_in_spheres":
            d = d[d["alps_r25_dist_bilat"] > 0]
        elif pa["excl"] == "all_spheres_5mm":
            d = d[d["alps_r25_dist_bilat"] >= 5]
        d = complete(d, need).copy()
        x = d[pa["var"]]
        if pa["coding"] == "high_median":
            cut = float(x.median())
            d["index"], term, cut_text = (x > cut).astype(float), "high", f"cut-off (median) {cut:.6g}"
        elif pa["coding"] == "low_mean":
            cut = float(x.mean())
            d["index"], term, cut_text = (x <= cut).astype(float), "low", f"cut-off (mean) {cut:.6g}"
        elif pa["coding"] == "per_unit":
            d["index"], term, cut_text = x, "alps", "per 1 unit of the index"
        elif pa["coding"] == "per_sd":
            d["index"], term, cut_text = d["z_" + pa["var"]], "alps_sd", "per 1 SD (primary-population SD)"
        else:
            d["index"], term, cut_text = d["z_" + pa["var"]], "alps", "per 1 SD (primary-population SD)"
        f = cox(d, ["index"], pa["covs"], pooled=False)
        b, se = coef(f, "index")
        readings = [(term, b)]
        if pa["coding"] == "per_sd_both":
            readings.append(("alps_reversed", -b))
        lo_pub, hi_pub = np.log(pa["published"][0]), np.log(pa["published"][1])
        for t, bb in readings:
            diff = min(abs(bb - lo_pub), abs(bb - hi_pub))
            rows.append(row("Q3", pa["item"], k, t, f["n"], f["events"], bb, se,
                            extra=f"{cut_text}; published {pa['published_text']}; "
                                  f"|log HR difference| {diff:.4f}; within 0.15: "
                                  f"{'yes' if diff <= 0.15 else 'no'}"))

    for k in cohorts:
        q = q4[k]
        lr, c, (beta, cov) = cutoff_search(q["x"], q["time"], q["event"], q["C"], q["ll0"],
                                           q["start_cov"])
        mean, sd = scales[k][S0_VAR]
        rows.append(row("Q4", "apparent", k, "high", q["n"], q["events"], beta[0],
                        np.sqrt(cov[0, 0]), p=lr_p(lr),
                        extra=f"cut-off {c * sd + mean:.8g} (index), {c:.8g} (SD units); LR {lr:.6g}"))
        lr_star = np.array([m[k] for _, m in perm_out])
        n_small = int((lr_star >= lr - TIE_TOL * max(1.0, lr)).sum())
        rows.append(row("Q4", "corrected", k, "high", q["n"], q["events"],
                        p=(1 + n_small) / (n_perm + 1),
                        extra=f"{n_small} of {n_perm} permutations with a smallest p at least as small"))
        cv = sorted([o for o in cv_out if o[0] == k], key=lambda o: o[1])
        logs_cv = np.array([o[2] for o in cv])
        rows.append(row("Q4", "cv", k, "high", q["n"], q["events"], b=float(np.median(logs_cv)),
                        extra=f"median of {n_rep} log HRs; log HR per repeat "
                              + " ".join(f"{h:.10g}" for h in logs_cv)))
        cut = float(np.median(q["x"]))
        beta, cov, ll = fit_cox(q["time"], q["event"],
                                np.column_stack([(q["x"] > cut).astype(float), q["C"]]),
                                start=np.r_[0.0, q["start_cov"]])
        rows.append(row("Q4", "median_split", k, "high", q["n"], q["events"], beta[0],
                        np.sqrt(cov[0, 0]), p=lr_p(2.0 * (ll - q["ll0"])),
                        extra=f"cut-off {cut * sd + mean:.8g} (index); LR p"))

    q5 = pp[pp[zCT].notna()]
    if q5[["roi_FA", "roi_MD"]].isna().any().any():
        refuse("region FA or MD missing for a primary-population patient with a valid control index")
    f_a = cox(q5, [zS0], C3, pooled=True)
    rows.append(row("Q5", "row_a", "pooled", "alps", f_a["n"], f_a["events"], *coef(f_a, zS0)))
    f_b = cox(q5, [zS0], C3 + ["roi_FA", "roi_MD"], pooled=True)
    rows.append(row("Q5", "row_b", "pooled", "alps", f_b["n"], f_b["events"], *coef(f_b, zS0)))
    f_c = cox(q5, [zCT], C3, pooled=True)
    rows.append(row("Q5", "row_c", "pooled", "ctrl", f_c["n"], f_c["events"], *coef(f_c, zCT)))
    f_d = cox(q5, [zS0, zCT], C3, pooled=True)
    b_a, se_a = coef(f_d, zS0)
    b_c, se_c = coef(f_d, zCT)
    rows.append(row("Q5", "row_d", "pooled", "alps", f_d["n"], f_d["events"], b_a, se_a))
    rows.append(row("Q5", "row_d", "pooled", "ctrl", f_d["n"], f_d["events"], b_c, se_c))
    V = f_d["cov"][:2, :2]
    diff, se_diff = b_a - b_c, float(np.sqrt(V[0, 0] + V[1, 1] - 2 * V[0, 1]))
    lo_d, hi_d = diff - Z975 * se_diff, diff + Z975 * se_diff
    if not supported:
        q5_reading = "no reading (Q1 not association supported)"
    elif (lo_d > 0 or hi_d < 0) and abs(b_a) > abs(b_c):
        q5_reading = "specific to the ALPS location"
    else:
        q5_reading = "not shown to be specific"
    rows.append(row("Q5", "difference", "pooled", "alps_minus_ctrl", f_d["n"], f_d["events"],
                    diff, se_diff, extra=f"reading={q5_reading}; lo/hi are exp of the limits"))

    dm = complete(s0, ["mgmt"])
    f_m = cox(dm, [zS0], C3 + ["mgmt"], pooled=True)
    rows.append(row("ROB", "mgmt", "pooled", "alps", f_m["n"], f_m["events"], *coef(f_m, zS0)))

    if ((s0["time"] == PH_CUT_DAYS) & (s0["event"] == 1)).any():
        raise RuntimeError("a death falls exactly on the 365.25-day cut")
    ds = split_at(s0, PH_CUT_DAYS)
    ds["alps_early"] = ds[zS0] * (1 - ds["late"])
    ds["alps_late"] = ds[zS0] * ds["late"]
    X, _ = design(ds, ["alps_early", "alps_late"], C3, pooled=True)
    beta, cov, _ = fit_cox(ds["time"].to_numpy(float), ds["event"].to_numpy(float), X,
                           ds["cohort"].to_numpy(), entry=ds["entry"].to_numpy(float))
    se_ph = np.sqrt(np.diag(cov))
    for j, term in ((0, "alps_0_12m"), (1, "alps_after_12m")):
        rows.append(row("ROB", "ph_split", "pooled", term, f_s0["n"], f_s0["events"],
                        beta[j], se_ph[j], extra=f"split at {PH_CUT_DAYS} days"))
    d_ph = beta[1] - beta[0]
    se_dph = float(np.sqrt(cov[0, 0] + cov[1, 1] - 2 * cov[0, 1]))
    rows.append(row("ROB", "ph_split", "pooled", "after_minus_before", f_s0["n"], f_s0["events"],
                    d_ph, se_dph, extra="Wald, joint covariance; hr/lo/hi are exp of the log-scale values"))

    if len(cohorts) == 2:
        di = s0.copy()
        di["alps_x_upenn"] = di[zS0] * (di["cohort"] == "UPENN-GBM")
        f_i = cox(di, [zS0, "alps_x_upenn"], C3, pooled=True)
        rows.append(row("ROB", "interaction", "pooled", "alps:UPENN-GBM", f_i["n"],
                        f_i["events"], *coef(f_i, "alps_x_upenn"),
                        extra="difference UPENN minus UCSF in log HR per SD"))

    res = pd.DataFrame(rows, columns=["question", "item", "cohort", "term", "n", "events",
                                      "loghr", "se", "hr", "lo", "hi", "p", "extra"])
    res["n"] = res["n"].astype("Int64")
    res["events"] = res["events"].astype("Int64")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(out_path, index=False, float_format="%.10g")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohorts", nargs="+", default=list(COHORTS), choices=COHORTS,
                    help="cohorts in the study (UPENN only if it passed the inclusion rule)")
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--workers", type=int, default=None,
                    help=f"worker processes (default {MAX_WORKERS})")
    a = ap.parse_args()
    if "UCSF-PDGM" not in a.cohorts:
        refuse("UCSF-PDGM is always in the study")
    cohorts = tuple(k for k in COHORTS if k in a.cohorts)
    data_root = Path(os.environ.get("DATA_ROOT", DEFAULT_DATA_ROOT)).expanduser()
    print(f"data root: {data_root}\ncohorts: {', '.join(cohorts)}", flush=True)
    res = run(data_root, a.out, cohorts, workers=a.workers)
    print(f"{len(res)} rows written to {a.out}")


if __name__ == "__main__":
    sys.exit(main())

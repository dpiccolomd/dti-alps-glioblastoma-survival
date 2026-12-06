#!/usr/bin/env python
import argparse
import datetime as dt
import hashlib
import io
import json
import os
import re
import tempfile
import zipfile

import pandas as pd

DATA_ROOT = os.environ["DATA_ROOT"]
MISSING = {"", "na", "n/a", "nan", "not available", "unknown", "not applicable"}
REPORT_KEYS = [
    "cohort", "run", "script_sha256", "reason", "raw_file", "raw_sha256", "encoding", "time_origin",
    "columns_baseline", "columns_sealed", "status_column", "death_levels", "alive_levels",
    "unknown_levels", "n_rows", "n_patients", "n_followup_rows_sealed",
    "n_patients_without_first_exam", "n_age_not_numeric", "eligibility_levels", "eligibility_flow",
    "n_clin_eligible", "n_clin_eligible_survival_known", "n_deaths_clin_eligible_survival_known",
    "baseline_sha256", "sealed_zip_sha256",
]


class Abort(SystemExit):
    pass


def _pid_ucsf(ids):
    m = ids.str.extract(r"^UCSF-PDGM-(\d+)(?:_FU\d+d)?$")[0]
    if m.isna().any():
        raise Abort(f"ABORT: {int(m.isna().sum())} IDs do not match the UCSF pattern")
    return "UCSF-PDGM-" + m.astype(int).map("{:04d}".format)


def _pid_upenn(ids):
    m = ids.str.extract(r"^(UPENN-GBM-\d{5})_\d\d$")[0]
    if m.isna().any():
        raise Abort(f"ABORT: {int(m.isna().sum())} IDs do not match the UPENN pattern")
    return m


def _elig_ucsf(b):
    age = pd.to_numeric(b["Age at MRI"], errors="coerce")
    return [
        ("adult (age at MRI >= 18)", age >= 18),
        ("diagnosis 'Glioblastoma, IDH-wildtype' (WHO 2021)",
         b["Final pathologic diagnosis (WHO 2021)"] == "Glioblastoma, IDH-wildtype"),
        ("IDH column 'wildtype'", b["IDH"] == "wildtype"),
        ("resected (EOR is GTR or STR)", b["EOR"].isin(["GTR", "STR"])),
    ]


def _elig_upenn(b):
    age = pd.to_numeric(b["Age_at_scan_years"], errors="coerce")
    return [
        ("adult (age at scan >= 18)", age >= 18),
        ("IDH1 recorded 'Wildtype'", b["IDH1"] == "Wildtype"),
        ("resected (GTR_over90percent is Y or N)", b["GTR_over90percent"].isin(["Y", "N"])),
    ]


COHORTS = {
    "UCSF-PDGM": dict(
        raw="UCSF-PDGM/clinical/raw/UCSF-PDGM-metadata_v5.csv",
        id="ID",
        patient_id=_pid_ucsf,
        first_exam=lambda ids: ~ids.str.contains("_FU"),
        first_exam_label="first exam of the patient (no _FU row)",
        baseline=["Sex", "Age at MRI", "WHO CNS Grade", "Final pathologic diagnosis (WHO 2021)",
                  "MGMT status", "MGMT index", "1p/19q", "IDH", "EOR", "Biopsy prior to imaging",
                  "BraTS21 ID", "BraTS21 Segmentation Cohort", "BraTS21 MGMT Cohort"],
        outcome=["1-dead 0-alive", "OS"],
        age="Age at MRI",
        elig_cols=["Final pathologic diagnosis (WHO 2021)", "IDH", "EOR"],
        time="OS",
        status="1-dead 0-alive",
        death_levels=["1"],
        alive_levels=["0"],
        unknown_levels=[""],
        status_like=["1-dead 0-alive"],
        time_like=["OS"],
        time_origin="initial diagnosis",
        eligibility=_elig_ucsf,
    ),
    "UPENN-GBM": dict(
        raw="UPENN-GBM/clinical/raw/UPENN-GBM_clinical_info_v2.1.csv",
        id="ID",
        patient_id=_pid_upenn,
        first_exam=lambda ids: ids.str.endswith("_11"),
        first_exam_label="pre-operative baseline scan (ID ends _11)",
        baseline=["Gender", "Age_at_scan_years", "IDH1", "MGMT", "KPS", "GTR_over90percent"],
        outcome=["Survival_from_surgery_days_UPDATED", "Survival_Status", "Survival_Censor",
                 "Time_since_baseline_preop", "PsP_TP_score"],
        age="Age_at_scan_years",
        elig_cols=["IDH1", "GTR_over90percent"],
        time=["Survival_from_surgery_days_UPDATED", "Survival_Censor"],
        status="Survival_Status",
        death_levels=["Deceased"],
        alive_levels=["Alive", "Lost to Follow-up", "Deceased - uncertain date of death"],
        unknown_levels=[],
        status_like=["Survival_Status"],
        time_like=["Survival_from_surgery_days_UPDATED", "Survival_Censor"],
        time_origin="surgery",
        eligibility=_elig_upenn,
    ),
}


def norm(x):
    return re.sub(r"\s+", " ", str(x).replace("\xa0", " ").replace("�", " ")).strip()


def sha256(b):
    return hashlib.sha256(b).hexdigest()


def script_sha():
    return sha256(open(os.path.abspath(__file__), "rb").read())


def read_raw(raw):
    for enc in ("utf-8-sig", "cp1252"):
        try:
            df = pd.read_csv(io.BytesIO(raw), dtype=str, keep_default_na=False, encoding=enc)
            break
        except UnicodeDecodeError:
            continue
    else:
        raise Abort("ABORT: file is neither UTF-8 nor cp1252")
    df.columns = [norm(c) for c in df.columns]
    if pd.Index(df.columns).duplicated().any():
        raise Abort("ABORT: column names collide after whitespace normalisation")
    for c in df.columns:
        df[c] = df[c].map(norm)
    if enc != "utf-8-sig" and any(df[c].str.contains("\u00c2|\u00c3").any() for c in df.columns):
        raise Abort("ABORT: mixed encoding (UTF-8 text decoded as cp1252); fix the file encoding first")
    return df, enc


def check_columns(df, cfg):
    known = [cfg["id"]] + cfg["baseline"] + cfg["outcome"]
    extra = [c for c in df.columns if c not in known]
    missing = [c for c in known if c not in df.columns]
    if extra or missing:
        raise Abort(f"ABORT: unclassified columns {extra}; expected but absent {missing}. "
                    "Classify every column before splitting.")
    if set(cfg["baseline"]) & set(cfg["outcome"]):
        raise Abort("ABORT: a column is classified twice")
    if df[cfg["id"]].duplicated().any() or (df[cfg["id"]] == "").any():
        raise Abort("ABORT: duplicated or empty IDs")


def paths(cohort, root, cfg):
    cdir = os.path.join(root, cohort, "clinical")
    return dict(cdir=cdir, sealed_dir=os.path.join(cdir, "sealed"),
                raw=os.path.join(root, cfg["raw"]),
                zip=os.path.join(cdir, "sealed", f"outcomes_{cohort}.zip"),
                base=os.path.join(cdir, f"baseline_{cohort}.csv"),
                report=os.path.join(cdir, f"clinical_report_{cohort}.json"))


def log_access(sealed_dir, action, note):
    os.makedirs(sealed_dir, exist_ok=True)
    with open(os.path.join(sealed_dir, "ACCESS_LOG.txt"), "a") as f:
        f.write(f"{dt.datetime.now().isoformat(timespec='seconds')}\t{action}\t"
                f"script_sha256={script_sha()}\t{note}\n")


def load(cohort, root, cfg):
    p = paths(cohort, root, cfg)
    if os.path.lexists(p["raw"]):
        if os.path.islink(p["raw"]):
            raise Abort("ABORT: the raw clinical file is a symbolic link; copy the file instead")
        return open(p["raw"], "rb").read(), "raw"
    if os.path.exists(p["zip"]):
        with zipfile.ZipFile(p["zip"]) as z:
            return z.read(os.path.basename(cfg["raw"])), "sealed"
    raise Abort(f"ABORT: neither {p['raw']} nor {p['zip']} exists")


def parse_time(df, cfg, col=None):
    txt = df[col or cfg["time"]]
    plain = txt.str.fullmatch(r"\d+(\.\d+)?")
    t = pd.to_numeric(txt.where(plain), errors="coerce")
    odd = ~plain & ~txt.str.lower().isin(MISSING)
    return t, int(odd.sum())


def atomic_write(path, data, mode=None):
    fd, tmp = tempfile.mkstemp(dir=os.path.dirname(path), prefix=".tmp_")
    try:
        with os.fdopen(fd, "wb") as f:
            f.write(data)
        if mode is not None:
            os.chmod(tmp, mode)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def event_time(df, cfg):
    cols = cfg["time"] if isinstance(cfg["time"], list) else [cfg["time"]]
    t, n_odd, filled = None, 0, pd.Series(0, index=df.index)
    for c in cols:
        tc, odd = parse_time(df, cfg, c)
        n_odd += odd
        filled += tc.notna().astype(int)
        t = tc if t is None else t.fillna(tc)
    return t, n_odd, int((filled > 1).sum())


def cmd_inspect(cohort, root, cfg=None):
    cfg = cfg or COHORTS[cohort]
    raw, src = load(cohort, root, cfg)
    df, enc = read_raw(raw)
    check_columns(df, cfg)
    log_access(paths(cohort, root, cfg)["sealed_dir"], "inspect",
               f"source={src}\tmarginal level counts of status-like columns; no covariate")
    print(f"[{cohort}] rows {len(df)} (source: {src}, encoding {enc})")
    for c in cfg["status_like"]:
        if df[c].nunique() > 10:
            raise Abort(f"ABORT: {c!r} has more than 10 levels; it is not a status column")
        print(f"  status-like column {c!r}: level counts {df[c].value_counts().to_dict()}")
    if len(cfg["status_like"]) == 2:
        a, b = cfg["status_like"]
        print(f"  cross-tabulation {a!r} (rows) x {b!r} (columns):")
        print("   " + pd.crosstab(df[a], df[b]).to_string().replace("\n", "\n   "))
    for tc in cfg["time_like"]:
        t, n_odd = parse_time(df, cfg, tc)
        print(f"  time-like column {tc!r}: plain non-negative number {int(t.notna().sum())}, "
              f"missing-coded {int(t.isna().sum()) - n_odd}, other {n_odd}")
        for c in cfg["status_like"]:
            tab = pd.crosstab(df[c], t.notna().map({True: "number", False: "not a number"}))
            print(f"    {c!r} x availability of {tc!r}:\n     " + tab.to_string().replace("\n", "\n     "))


def split(cohort, root, cfg=None, reason="", quiet=False):
    cfg = cfg or COHORTS[cohort]
    if cfg["status"] is None:
        raise Abort(f"ABORT: status coding of {cohort} not set. Run `inspect`, then fill "
                    "status / death_levels / alive_levels / unknown_levels in COHORTS.")
    p = paths(cohort, root, cfg)
    if (os.path.exists(p["report"]) or os.path.exists(p["zip"])) and not reason:
        raise Abort("ABORT: this cohort was already split. A re-run reads the sealed outcomes "
                    "again; give --reason, which is written to the access log.")
    raw, src = load(cohort, root, cfg)
    log_access(p["sealed_dir"], "split-start", f"source={src}\treason={reason or 'first split'}")
    df, enc = read_raw(raw)
    check_columns(df, cfg)

    levels = set(df[cfg["status"]])
    declared = set(cfg["death_levels"]) | set(cfg["alive_levels"]) | set(cfg["unknown_levels"])
    if not levels <= declared:
        raise Abort(f"ABORT: {len(levels - declared)} status level(s) outside the declared coding")
    t, n_odd, n_multi = event_time(df, cfg)
    if n_odd or n_multi:
        raise Abort(f"ABORT: {n_odd} time entries are neither a plain non-negative number nor a "
                    f"missing-value code; {n_multi} rows have more than one time value")
    known = t.notna() & df[cfg["status"]].isin(cfg["death_levels"] + cfg["alive_levels"])
    died = df[cfg["status"]].isin(cfg["death_levels"])

    pid = cfg["patient_id"](df[cfg["id"]])
    first = cfg["first_exam"](df[cfg["id"]])
    if pid[first].duplicated().any():
        raise Abort("ABORT: a patient has more than one first-exam row")
    base = df.loc[first, [cfg["id"]] + cfg["baseline"]].copy()
    base.insert(1, "patient_id", pid[first])
    flow = [("rows in the clinical table", len(df)), (cfg["first_exam_label"], len(base))]
    keep = pd.Series(True, index=base.index)
    for label, mask in cfg["eligibility"](base):
        keep &= mask.fillna(False)
        flow.append((label, int(keep.sum())))
    base["clin_eligible_early"] = keep.astype(int)
    base["survival_known"] = known[first].astype(int)
    base = base.sort_values(cfg["id"], kind="mergesort").reset_index(drop=True)
    age = pd.to_numeric(df.loc[first, cfg["age"]], errors="coerce")

    elig_known = keep & known[first]
    report = dict(
        cohort=cohort,
        run=dt.datetime.now().isoformat(timespec="seconds"),
        script_sha256=script_sha(),
        reason=reason,
        raw_file=os.path.basename(cfg["raw"]),
        raw_sha256=sha256(raw),
        encoding=enc,
        time_origin=cfg["time_origin"],
        columns_baseline=cfg["baseline"],
        columns_sealed=cfg["outcome"],
        status_column=cfg["status"],
        death_levels=cfg["death_levels"],
        alive_levels=cfg["alive_levels"],
        unknown_levels=cfg["unknown_levels"],
        n_rows=len(df),
        n_patients=int(pid.nunique()),
        n_followup_rows_sealed=int((~first).sum()),
        n_patients_without_first_exam=int(pid.nunique() - pid[first].nunique()),
        n_age_not_numeric=int(age.isna().sum()),
        eligibility_levels={c: df.loc[first, c].value_counts().to_dict() for c in cfg["elig_cols"]},
        eligibility_flow=flow,
        n_clin_eligible=int(keep.sum()),
        n_clin_eligible_survival_known=int(elig_known.sum()),
        n_deaths_clin_eligible_survival_known=int((elig_known & died[first]).sum()),
    )

    os.makedirs(p["sealed_dir"], exist_ok=True)
    if src == "raw":
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr(f"outcome_{cohort}.csv", df[[cfg["id"]] + cfg["outcome"]].to_csv(index=False))
            z.writestr(os.path.basename(cfg["raw"]), raw)
        atomic_write(p["zip"], buf.getvalue(), mode=0o400)
    with zipfile.ZipFile(p["zip"]) as z:
        if sha256(z.read(os.path.basename(cfg["raw"]))) != report["raw_sha256"]:
            raise Abort("ABORT: sealed archive does not hold the raw file that was read")
    atomic_write(p["base"], base.to_csv(index=False).encode("utf-8"))
    report["baseline_sha256"] = sha256(open(p["base"], "rb").read())
    report["sealed_zip_sha256"] = sha256(open(p["zip"], "rb").read())
    if list(report) != REPORT_KEYS:
        raise Abort("ABORT: report fields changed; update REPORT_KEYS and the registration")
    log_access(p["sealed_dir"], "split-done",
               f"source={src}\treason={reason or 'first split'}\teligible={report['n_clin_eligible']}"
               f"\tknown={report['n_clin_eligible_survival_known']}"
               f"\tdeaths={report['n_deaths_clin_eligible_survival_known']}")
    atomic_write(p["report"], json.dumps(report, indent=2).encode("utf-8"))
    if src == "raw":
        os.remove(p["raw"])

    if not quiet:
        print(f"[{cohort}] encoding {enc}; time origin: {cfg['time_origin']}; "
              f"patients {report['n_patients']}; follow-up rows sealed "
              f"{report['n_followup_rows_sealed']}; ages not numeric {report['n_age_not_numeric']}")
        for c, lv in report["eligibility_levels"].items():
            print(f"  levels of {c!r} (first exams): {lv}")
        for label, n in flow:
            print(f"  {n:5d}  {label}")
        print(f"  {report['n_clin_eligible_survival_known']:5d}  ... with known survival")
        print(f"  {report['n_deaths_clin_eligible_survival_known']:5d}  DEATHS among them (aggregate)")
        print(f"  baseline -> {p['base']}\n  sealed   -> {p['zip']} (read-only); raw CSV removed")
    return report


def unseal(cohort, root, manifest, reason, cfg=None, quiet=False):
    cfg = cfg or COHORTS[cohort]
    if not reason:
        raise Abort("ABORT: unsealing needs --reason")
    p = paths(cohort, root, cfg)
    exposure = os.path.join(root, cohort, f"exposure_{cohort}.csv")
    if not os.path.exists(exposure):
        raise Abort("ABORT: no exposure table for this cohort")
    digest = sha256(open(exposure, "rb").read())
    if not manifest or not os.path.exists(manifest) or digest not in open(manifest).read():
        raise Abort("ABORT: the exposure table is not the one named in the freeze manifest; "
                    "outcomes stay sealed")
    raw, src = load(cohort, root, cfg)
    log_access(p["sealed_dir"], "unseal-start", f"source={src}\treason={reason}\texposure_sha256={digest}")
    df, _ = read_raw(raw)
    check_columns(df, cfg)
    t, n_odd, n_multi = event_time(df, cfg)
    if n_odd or n_multi:
        raise Abort("ABORT: time columns are not as declared")
    first = cfg["first_exam"](df[cfg["id"]])
    known = t.notna() & df[cfg["status"]].isin(cfg["death_levels"] + cfg["alive_levels"])
    out = pd.DataFrame({"patient_id": cfg["patient_id"](df[cfg["id"]]), "time_days": t,
                        "event": df[cfg["status"]].isin(cfg["death_levels"]).astype(int)})[first & known]
    wanted = set(pd.read_csv(exposure, dtype=str, usecols=["patient_id"])["patient_id"])
    out = out[out["patient_id"].isin(wanted)].sort_values("patient_id", kind="mergesort")
    if set(out["patient_id"]) != wanted:
        raise Abort(f"ABORT: {len(wanted - set(out['patient_id']))} patients of the exposure table have no outcome")
    dest = os.path.join(p["cdir"], "unsealed")
    os.makedirs(dest, exist_ok=True)
    path = os.path.join(dest, f"outcome_{cohort}.csv")
    atomic_write(path, out.to_csv(index=False).encode("utf-8"))
    log_access(p["sealed_dir"], "unseal-done", f"rows={len(out)}\tevents={int(out['event'].sum())}")
    if not quiet:
        print(f"[{cohort}] outcomes written for {len(out)} patients, {int(out['event'].sum())} deaths -> {path}")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=["inspect", "split", "unseal"])
    ap.add_argument("--cohort", choices=list(COHORTS))
    ap.add_argument("--root", default=DATA_ROOT)
    ap.add_argument("--reason", default="")
    ap.add_argument("--manifest", default=None, help="time-stamped freeze manifest (unseal only)")
    a = ap.parse_args()
    if not a.cohort:
        ap.error("--cohort is required")
    if a.command == "inspect":
        cmd_inspect(a.cohort, a.root)
    elif a.command == "unseal":
        unseal(a.cohort, a.root, a.manifest, a.reason)
    else:
        split(a.cohort, a.root, reason=a.reason)

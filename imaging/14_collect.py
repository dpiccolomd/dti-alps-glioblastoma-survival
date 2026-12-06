#!/usr/bin/env python
import argparse
import collections
import csv
import json
import os

from alps_lib import ALIGNMENT, DATA_ROOT, MEASURE_VERSION, subject_paths, write_json

SETS = [("alps", 2.5), ("alps", 5.0), ("ctrl", 2.5)]
FRAMES = ("reoriented", "notreoriented")


def tag(setname, r):
    return f"{setname}_r{str(r).replace('.', '')}"


def baseline_rows(cohort):
    path = os.path.join(DATA_ROOT, cohort, "clinical", f"baseline_{cohort}.csv")
    rows = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["clin_eligible_early"] != "1" or r["survival_known"] != "1":
                continue
            if cohort == "UCSF-PDGM":
                cov = dict(age=float(r["Age at MRI"]), sex=r["Sex"],
                           resection_gtr={"GTR": 1, "STR": 0}[r["EOR"]],
                           mgmt={"positive": 1, "negative": 0}.get(r["MGMT status"], ""))
            else:
                cov = dict(age=float(r["Age_at_scan_years"]), sex=r["Gender"],
                           resection_gtr={"Y": 1, "N": 0}[r["GTR_over90percent"]],
                           mgmt={"Methylated": 1, "Unmethylated": 0}.get(r["MGMT"], ""))
            rows[r["patient_id"]] = cov
    return rows


def protocol_ok(cohort, pid, reg):
    if cohort == "UCSF-PDGM":
        return reg is not None and reg["volumes"] == 56 and reg["bvals"] == [0, 2000]
    p = os.path.join(DATA_ROOT, cohort, "preproc", pid, "protocol.json")
    return os.path.exists(p) and bool(json.load(open(p)).get("eligible"))


def not_processed_reason(cohort, pid, d, measured, current, side_check):
    if cohort == "UPENN-GBM":
        dicom = os.path.join(DATA_ROOT, cohort, "dicom", pid)
        if not (os.path.isdir(dicom) and any(n.startswith("series_") and n.endswith(".zip") for n in os.listdir(dicom))):
            return "no pre-operative diffusion series in the archive"
        proto = os.path.join(DATA_ROOT, cohort, "preproc", pid, "protocol.json")
        if os.path.exists(proto) and not json.load(open(proto)).get("eligible"):
            return "scheme not as expected"
    failed = os.path.join(d, "register.failed.json")
    if os.path.exists(failed):
        return json.load(open(failed)).get("reason", "failure in the alignment step")
    if side_check == "disagrees":
        return "tumour side contradicts the providers' segmentation"
    if measured and not current:
        return "result of an older pipeline version"
    if os.path.exists(os.path.join(d, "failed.txt")):
        return "other failure, at " + open(os.path.join(d, "failed.txt")).readline().strip()
    return "not processed yet"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["UCSF-PDGM", "UPENN-GBM"])
    ap.add_argument("--ids", default="all", choices=["all", "pilot"])
    a = ap.parse_args()
    base = baseline_rows(a.cohort)
    ids = sorted(base)
    if a.ids == "pilot":
        pilot = set(open(os.path.join(DATA_ROOT, a.cohort, "meta", "pilot_ids.txt")).read().split())
        ids = [i for i in ids if i in pilot]

    out_rows, stale, reasons = [], [], collections.Counter()
    for pid in ids:
        d = subject_paths(a.cohort, pid)["out"]
        reg = json.load(open(os.path.join(d, "register.done.json"))) if os.path.exists(os.path.join(d, "register.done.json")) else None
        mpath = os.path.join(d, "measures.json")
        m = json.load(open(mpath)) if os.path.exists(mpath) else None
        current = bool(m and reg and reg.get("alignment") == ALIGNMENT and m.get("measure_version") == MEASURE_VERSION)
        if m and not current:
            stale.append(pid)
        side_check = m["tumour"].get("side_check", "") if current else ""
        row = dict(patient_id=pid, cohort=a.cohort, **base[pid], protocol_ok=int(protocol_ok(a.cohort, pid, reg)),
                   processed=int(current and side_check != "disagrees"),
                   alignment_r="" if not current else round(reg["alignment_correlation"], 4), side_check=side_check)
        if not row["processed"]:
            reasons[not_processed_reason(a.cohort, pid, d, m, current, side_check)] += 1
            row["primary_population"] = 0
            out_rows.append(row)
            continue
        t, s, ix = m["tumour"], m["spheres"], m["index"]
        contra = "R" if t["side"] == "L" else "L"
        row.update(tumour_side=t["side"], lateral_fraction=round(t["lateral_fraction"], 4),
                   lateralised=int(t["lateralised"]), contralateral_core=int(t["contralateral_core"]),
                   core_volume_ml=round(t["core_volume_ml"], 3), edema_volume_ml=round(t["edema_volume_ml"], 3),
                   enhancing_volume_ml=round(t["enhancing_volume_ml"], 3), whole_volume_ml=round(t["whole_volume_ml"], 3),
                   segmentation=t["segmentation"],
                   registration_r=round(m["registration_fa_correlation_contralateral"], 4))
        pattern = []
        for setname, r in SETS:
            k = f"{setname}_r{r}"
            for frame in FRAMES:
                if setname == "ctrl" and frame == "notreoriented":
                    continue
                left, right = ix[f"{k}_L_{frame}"], ix[f"{k}_R_{frame}"]
                c = ix[f"{k}_{contra}_{frame}"]
                short = "reor" if frame == "reoriented" else "noreor"
                row[f"{tag(setname, r)}_{short}_contra"] = "" if c is None else c
                row[f"{tag(setname, r)}_{short}_bilat"] = "" if (left is None or right is None) else (left + right) / 2
            sph = {h: [s[f"{k}_{h}_proj"], s[f"{k}_{h}_assoc"]] for h in "LR"}
            ok_c = all(x["valid"] for x in sph[contra])
            ok_b = all(x["valid"] for h in "LR" for x in sph[h])
            row[f"{tag(setname, r)}_dist_contra"] = round(min(x["min_distance_to_lesion_mm"] for x in sph[contra]), 2)
            row[f"{tag(setname, r)}_dist_bilat"] = round(min(x["min_distance_to_lesion_mm"] for h in "LR" for x in sph[h]), 2)
            row[f"{tag(setname, r)}_retained_contra"] = round(min(x["retained_fraction"] for x in sph[contra]), 3)
            pattern.append(f"{tag(setname, r)}:{'c' if ok_c else '-'}{'b' if ok_b else '-'}")
        row["valid_pattern"] = " ".join(p for p in pattern if p.startswith("alps"))
        cs = [s[f"alps_r2.5_{contra}_proj"], s[f"alps_r2.5_{contra}_assoc"]]
        n = sum(x["n_retained"] for x in cs)
        if n and all("mean_FA" in x for x in cs):
            row["roi_FA"] = sum(x["mean_FA"] * x["n_retained"] for x in cs) / n
            row["roi_MD"] = sum(x["mean_MD"] * x["n_retained"] for x in cs) / n
        row["primary_population"] = int(row["protocol_ok"] and row["lateralised"] and not row["contralateral_core"]
                                        and row["alps_r25_reor_contra"] != "")
        out_rows.append(row)

    cols = []
    for r in out_rows:
        cols += [c for c in r if c not in cols]
    name = f"exposure_{a.cohort}{'_pilot' if a.ids == 'pilot' else ''}.csv"
    path = os.path.join(DATA_ROOT, a.cohort, name)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, restval="")
        w.writeheader()
        w.writerows(out_rows)
    n = len(out_rows)
    k = lambda c: sum(1 for r in out_rows if r.get(c) not in ("", 0, None))
    print(f"{a.cohort} ({a.ids}): {n} clinically eligible | processed {k('processed')} | protocol ok {k('protocol_ok')} | "
          f"lateralised {k('lateralised')} | contralateral core {k('contralateral_core')} | "
          f"valid contralateral index (2.5 mm, reoriented) {k('alps_r25_reor_contra')} | primary population {k('primary_population')}")
    print("written:", path)
    print("not processed, by reason:", dict(reasons) or "none")
    write_json(os.path.join(DATA_ROOT, a.cohort, "meta", f"not_processed_reasons{'_pilot' if a.ids == 'pilot' else ''}.json"),
               dict(reasons))
    if stale:
        print(f"WARNING: {len(stale)} patients have results of an older pipeline version and were counted as not processed")
    n_side = sum(1 for r in out_rows if r.get("side_check") == "disagrees")
    if n_side:
        print(f"NOTE: tumour side contradicts the providers' segmentation in {n_side} patients (not processed)")


if __name__ == "__main__":
    main()

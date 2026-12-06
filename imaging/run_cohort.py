#!/usr/bin/env python
import argparse
import csv
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

from alps_lib import ALIGNMENT, DATA_ROOT, MEASURE_VERSION, subject_paths

HERE = os.path.dirname(os.path.abspath(__file__))


def target_ids(cohort, which):
    c = os.path.join(DATA_ROOT, cohort)
    if which == "pilot":
        return open(os.path.join(c, "meta", "pilot_ids.txt")).read().split()
    with open(os.path.join(c, "clinical", f"baseline_{cohort}.csv")) as f:
        ids = sorted(r["patient_id"] for r in csv.DictReader(f) if r["clin_eligible_early"] == "1")
    pilot = open(os.path.join(c, "meta", "pilot_ids.txt")).read().split()
    return [p for p in pilot if p in ids] + [p for p in ids if p not in pilot]


def inputs_ready(cohort, pid):
    c = os.path.join(DATA_ROOT, cohort)
    if cohort == "UCSF-PDGM":
        p = subject_paths(cohort, pid)
        return all(os.path.exists(p[k]) for k in ("dwi", "bvec", "fa_released", "seg"))
    if os.path.exists(lock_path(cohort, pid)):
        return False
    d = os.path.join(c, "dicom", pid)
    has_zip = os.path.isdir(d) and any(n.startswith("series_") and n.endswith(".zip") for n in os.listdir(d))
    return has_zip and os.path.isdir(os.path.join(c, "nifti_tcia", pid))


def finished(cohort, pid):
    import json
    d = subject_paths(cohort, pid)["out"]
    if os.path.exists(os.path.join(d, "failed.txt")):
        return True
    if os.path.exists(os.path.join(d, "qc.png")):
        done, meas = os.path.join(d, "register.done.json"), os.path.join(d, "measures.json")
        return (os.path.exists(done) and json.load(open(done)).get("alignment") == ALIGNMENT
                and os.path.exists(meas) and json.load(open(meas)).get("measure_version") == MEASURE_VERSION)
    proto = os.path.join(DATA_ROOT, cohort, "preproc", pid, "protocol.json")
    if cohort == "UPENN-GBM" and os.path.exists(proto):
        return not json.load(open(proto)).get("eligible", False)
    return False


def lock_path(cohort, pid):
    return os.path.join(DATA_ROOT, cohort, "locks", pid + ".lock")


def one(cohort, pid, pe):
    lp = lock_path(cohort, pid)
    os.makedirs(os.path.dirname(lp), exist_ok=True)
    try:
        os.close(os.open(lp, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
    except FileExistsError:
        return pid, "taken by another runner", 0.0
    try:
        if finished(cohort, pid):
            return pid, "taken by another runner", 0.0
        return _one(cohort, pid, pe)
    finally:
        if os.path.exists(lp):
            os.remove(lp)


def _one(cohort, pid, pe):
    steps = []
    if cohort == "UPENN-GBM":
        steps.append(["10_preprocess_upenn.py", "--pid", pid, "--pe", pe])
    steps += [[s, "--cohort", cohort, "--pid", pid] for s in ("11_tensor_register.py", "12_measure.py", "13_qc_picture.py")]
    t0 = time.time()
    for s in steps:
        if cohort == "UPENN-GBM" and s[0] != "10_preprocess_upenn.py":
            import json
            proto = os.path.join(DATA_ROOT, cohort, "preproc", pid, "protocol.json")
            if not json.load(open(proto)).get("eligible", False):
                return pid, "protocol not met", time.time() - t0
        r = subprocess.run([sys.executable, os.path.join(HERE, s[0])] + s[1:], capture_output=True, text=True)
        if r.returncode != 0:
            d = subject_paths(cohort, pid)["out"]
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "failed.txt"), "w") as f:
                f.write(f"{s[0]}\n{r.stderr[-2000:]}\n")
            return pid, f"FAILED at {s[0]}", time.time() - t0
    return pid, "ok", time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["UCSF-PDGM", "UPENN-GBM"])
    ap.add_argument("--ids", default="pilot", choices=["pilot", "all"])
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--pe", default="header")
    ap.add_argument("--wait", action="store_true")
    a = ap.parse_args()
    ids = target_ids(a.cohort, a.ids)
    counts, n_done, t_start = {}, 0, time.time()
    idle = 0
    while True:
        todo = [p for p in ids if not finished(a.cohort, p) and inputs_ready(a.cohort, p)]
        if not todo:
            left = [p for p in ids if not finished(a.cohort, p)]
            if not a.wait or not left or idle >= 36:
                break
            idle += 1
            time.sleep(600)
            continue
        idle = 0
        with ThreadPoolExecutor(a.jobs) as ex:
            for fut in as_completed([ex.submit(one, a.cohort, p, a.pe) for p in todo]):
                pid, status, dt = fut.result()
                n_done += 1
                counts[status.split(" at ")[0]] = counts.get(status.split(" at ")[0], 0) + 1
                if status == "taken by another runner":
                    continue
                if status != "ok" or n_done % 10 == 0 or n_done <= 3:
                    print(f"[{n_done}] {status} ({dt / 60:.1f} min) | totals {counts} | "
                          f"{(time.time() - t_start) / 3600:.1f} h", flush=True)
    left = [p for p in ids if not finished(a.cohort, p)]
    print(f"FINISHED: {counts}; not processed (inputs missing): {len(left)}", flush=True)


if __name__ == "__main__":
    main()

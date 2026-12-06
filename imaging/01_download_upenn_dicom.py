#!/usr/bin/env python
import argparse
import csv
import json
import os
import random
import re
import sys
import time
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = os.environ["DATA_ROOT"]
COHORT = os.path.join(ROOT, "UPENN-GBM")
API = "https://services.cancerimagingarchive.net/nbia-api/services/v1"
UA = {"User-Agent": "research-client/1.0"}
SEED = 20261115
DIFF = re.compile(r"dti|diff|mddw|dwi|tensor", re.I)


def wait_for_network(max_hours=48):
    import time as _t
    import urllib.request as _u
    t0 = _t.time()
    while _t.time() - t0 < max_hours * 3600:
        try:
            _u.urlopen(_u.Request("https://www.cancerimagingarchive.net/", method="HEAD",
                                  headers={"User-Agent": "research-client/1.0"}), timeout=20)
            return True
        except Exception:
            _t.sleep(60)
    return False


def targets():
    with open(os.path.join(COHORT, "clinical", "baseline_UPENN-GBM.csv")) as f:
        elig = {r["patient_id"] for r in csv.DictReader(f) if r["clin_eligible_early"] == "1"}
    with open(os.path.join(COHORT, "meta", "UPENN-GBM_data_availability.csv")) as f:
        avail = {r["ID"][:-3] for r in csv.DictReader(f)
                 if r["ID"].endswith("_11") and r["DTI imaging"].strip().lower() == "available"}
    series = json.load(open(os.path.join(COHORT, "meta", "nbia_getSeries_UPENN-GBM.json")))
    by_pat = {}
    for s in series:
        if DIFF.search(s.get("SeriesDescription") or "") and s["PatientID"] in elig & avail:
            by_pat.setdefault(s["PatientID"], []).append(s)
    out = {}
    for pid, ss in by_pat.items():
        first_study = min(ss, key=lambda s: (s.get("StudyDate") or "", s["StudyInstanceUID"]))["StudyInstanceUID"]
        out[pid] = [s for s in ss if s["StudyInstanceUID"] == first_study]
    return elig, avail, out


def fetch(pid, s):
    dest = os.path.join(COHORT, "dicom", pid)
    os.makedirs(dest, exist_ok=True)
    zpath = os.path.join(dest, f"series_{s['SeriesInstanceUID'][-12:]}.zip")
    for attempt in range(8):
        if os.path.exists(zpath):
            try:
                with zipfile.ZipFile(zpath) as z:
                    n = sum(1 for i in z.namelist() if i.lower().endswith(".dcm"))
                    intact = z.testzip() is None
                if n == int(s["ImageCount"]) and intact:
                    return pid, True, n
            except zipfile.BadZipFile:
                pass
            os.remove(zpath)
        try:
            req = urllib.request.Request(f"{API}/getImage?SeriesInstanceUID={s['SeriesInstanceUID']}", headers=UA)
            with urllib.request.urlopen(req, timeout=600) as r, open(zpath + ".part", "wb") as f:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    f.write(chunk)
            os.replace(zpath + ".part", zpath)
        except Exception:
            time.sleep(10 * (attempt + 1))
            wait_for_network()
    return pid, False, 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    elig, avail, tg = targets()
    ids = sorted(tg)
    print(f"eligible {len(elig)} | with pre-operative diffusion listed {len(elig & avail)} | "
          f"with a diffusion series in NBIA {len(ids)} | series to fetch {sum(len(v) for v in tg.values())}",
          flush=True)
    pilot = sorted(random.Random(SEED).sample(ids, 20))
    os.makedirs(os.path.join(COHORT, "meta"), exist_ok=True)
    with open(os.path.join(COHORT, "meta", "pilot_ids.txt"), "w") as f:
        f.write("\n".join(pilot) + "\n")
    order = pilot + [i for i in ids if i not in pilot]
    if a.limit:
        order = order[:a.limit]
    jobs = [(pid, s) for pid in order for s in tg[pid]]
    t0, ok, bad = time.time(), 0, []
    with ThreadPoolExecutor(a.workers) as ex:
        futs = [ex.submit(fetch, pid, s) for pid, s in jobs]
        for k, fut in enumerate(as_completed(futs), 1):
            pid, good, n = fut.result()
            ok += good
            if not good:
                bad.append(pid)
            if k % 20 == 0 or k == len(futs):
                print(f"[{k}/{len(futs)}] ok {ok}, failed {len(bad)} ({(time.time() - t0) / 60:.0f} min)", flush=True)
    print(f"FINISHED: {ok} series complete, {len(bad)} failed, {(time.time() - t0) / 3600:.1f} h", flush=True)
    if bad:
        print("failed:", " ".join(sorted(set(bad))), flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()

#!/usr/bin/env python
import argparse
import glob
import json
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

import nibabel as nib
import numpy as np

from alps_lib import ALIGNMENT, DATA_ROOT, MIN_ALIGNMENT_R, subject_paths, write_json


def alignment(cohort, pid, tmp):
    p = subject_paths(cohort, pid)
    d = p["out"]
    out = os.path.join(tmp, pid + ".nii.gz")
    subprocess.run(["flirt", "-in", os.path.join(d, "dti_FA"), "-ref", p["fa_released"], "-applyxfm", "-init",
                    os.path.join(d, "fa2struct.mat"), "-out", out], check=True, capture_output=True)
    rel = nib.load(p["fa_released"])
    r = np.asarray(rel.dataobj, dtype=np.float32)
    v = np.asarray(nib.load(out).dataobj, dtype=np.float32)
    os.remove(out)
    both = (r > 0) & (v > 0)
    corr = float(np.corrcoef(v[both], r[both])[0, 1]) if both.sum() > 1000 else float("nan")
    seg = nib.load(p["seg"])
    s = np.asarray(seg.dataobj) > 0
    x_les = nib.affines.apply_affine(seg.affine, np.array(np.nonzero(s)).T)[:, 0]
    x_brain = nib.affines.apply_affine(rel.affine, np.array(np.nonzero(r > 0)).T)[:, 0].mean()
    right = float((x_les > x_brain).mean()) if x_les.size else float("nan")
    m = json.load(open(os.path.join(d, "measures.json")))
    return dict(correlation=corr, coverage=float(both.sum() / max(1, (r > 0).sum())),
                lesion_share_right_of_brain_centre=right, side_from_segmentation="R" if right > 0.5 else "L",
                side_pipeline=m["tumour"]["side"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["UCSF-PDGM", "UPENN-GBM"])
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--ids", default="all", choices=["all", "pilot"])
    a = ap.parse_args()
    c = os.path.join(DATA_ROOT, a.cohort)
    ids = sorted(os.path.basename(os.path.dirname(f)) for f in glob.glob(os.path.join(c, "derivatives", "*", "measures.json")))
    ids = [p for p in ids if "-rot" not in p]
    version = lambda p: json.load(open(os.path.join(c, "derivatives", p, "register.done.json"))).get("alignment")
    old = [p for p in ids if version(p) != ALIGNMENT]
    ids = [p for p in ids if p not in set(old)]
    if old:
        print(f"{len(old)} patients still hold results from before amendment 5 and are left out")
    if a.ids == "pilot":
        pilot = set(open(os.path.join(c, "meta", "pilot_ids.txt")).read().split())
        ids = [p for p in ids if p in pilot]
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(a.jobs) as ex:
        res = dict(zip(ids, ex.map(lambda p: alignment(a.cohort, p, tmp), ids)))
    name = "alignment_check.json" if a.ids == "all" else "alignment_check_pilot.json"
    write_json(os.path.join(c, "meta", name), res)
    r = np.array([v["correlation"] for v in res.values()])
    cov = np.array([v["coverage"] for v in res.values()])
    side = sum(v["side_from_segmentation"] != v["side_pipeline"] for v in res.values())
    print(f"{a.cohort}: {len(res)} patients | correlation: median {np.nanmedian(r):.3f}, minimum {np.nanmin(r):.3f} | "
          f"below 0.80: {int((r < 0.80).sum())}, below 0.60: {int((r < 0.60).sum())} | "
          f"coverage: minimum {cov.min():.2f} | tumour side differs from the segmentation's own space: {side}")
    print("sorted correlations:", " ".join(f"{x:.2f}" for x in np.sort(r)))
    look = sorted(p for p, v in res.items() if not v["correlation"] >= 0.65)
    listing = os.path.join(c, "meta", "alignment_to_look_at" + ("" if a.ids == "all" else "_pilot") + ".txt")
    with open(listing, "w") as f:
        f.write("".join(p + "\n" for p in look))
    print(f"alignment correlation between {MIN_ALIGNMENT_R} and 0.65: {len(look)} patients, listed in {listing}")


if __name__ == "__main__":
    main()

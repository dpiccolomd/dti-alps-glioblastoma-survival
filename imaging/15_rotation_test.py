#!/usr/bin/env python
import argparse
import json
import os
import shutil
import subprocess
import sys

import nibabel as nib
import numpy as np
from scipy import ndimage as ndi

from alps_lib import DATA_ROOT, subject_paths, write_json

HERE = os.path.dirname(os.path.abspath(__file__))
DEG = 10.0


def rot(axis, deg):
    c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
    return {"x": np.array([[1, 0, 0], [0, c, -s], [0, s, c]]),
            "y": np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]]),
            "z": np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])}[axis]


def rotate_series(src_dwi, src_bvec, dst_dwi, dst_bvec, R):
    img = nib.load(src_dwi)
    A = img.affine
    data = np.asarray(img.dataobj, dtype=np.float32)
    centre = A[:3, :3] @ ((np.array(data.shape[:3]) - 1) / 2.0) + A[:3, 3]
    Ainv = np.linalg.inv(A)
    M = Ainv[:3, :3] @ R.T @ A[:3, :3]
    off = Ainv[:3, :3] @ (R.T @ (A[:3, 3] - centre) + centre) + Ainv[:3, 3]
    out = np.empty_like(data)
    for k in range(data.shape[3]):
        out[..., k] = ndi.affine_transform(data[..., k], M, offset=off, order=3, mode="constant", cval=0.0)
    np.clip(out, 0, None, out=out)
    nib.save(nib.Nifti1Image(out, A, img.header), dst_dwi)
    Q = A[:3, :3] / np.linalg.norm(A[:3, :3], axis=0)
    F = np.diag([-1.0, 1.0, 1.0]) if np.linalg.det(A[:3, :3]) > 0 else np.eye(3)
    T = F @ Q.T @ R @ Q @ F
    b = np.loadtxt(src_bvec)
    if b.shape[0] != 3:
        b = b.T
    np.savetxt(dst_bvec, T @ b, fmt="%.8f")


def make_pseudo(cohort, pid, tag, R):
    c = os.path.join(DATA_ROOT, cohort)
    p = subject_paths(cohort, pid)
    q = f"{pid}-rot{tag}"
    if cohort == "UCSF-PDGM":
        raw = os.path.join(c, "raw", q)
        os.makedirs(raw, exist_ok=True)
        rotate_series(p["dwi"], p["bvec"], f"{raw}/{q}_DTI_eddy_noreg.nii.gz", f"{raw}/{q}_DTI_eddy.eddy_rotated_bvecs", R)
        for name in ("DTI_eddy_FA.nii.gz", "tumor_segmentation.nii.gz"):
            dst = f"{raw}/{q}_{name}"
            if not os.path.exists(dst):
                os.symlink(os.path.join(c, "raw", pid, f"{pid}_{name}"), dst)
        return q, [raw]
    pre, nii = os.path.join(c, "preproc", q), os.path.join(c, "nifti_tcia", q)
    os.makedirs(pre, exist_ok=True)
    os.makedirs(nii, exist_ok=True)
    rotate_series(p["dwi"], p["bvec"], f"{pre}/dwi_eddy.nii.gz", f"{pre}/dwi_eddy.eddy_rotated_bvecs", R)
    shutil.copy(p["bval"], f"{pre}/dwi.bval")
    for src in (p["fa_released"], p["seg"]):
        dst = os.path.join(nii, os.path.basename(src).replace(pid, q))
        if not os.path.exists(dst):
            os.symlink(src, dst)
    return q, [pre, nii]


def primary(cohort, pid):
    m = json.load(open(os.path.join(subject_paths(cohort, pid)["out"], "measures.json")))
    contra = "R" if m["tumour"]["side"] == "L" else "L"
    return (m["index"][f"alps_r2.5_{contra}_reoriented"], m["index"][f"alps_r2.5_{contra}_notreoriented"],
            m["tumour"]["side"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["UCSF-PDGM", "UPENN-GBM"])
    ap.add_argument("--pid", required=True)
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    ref_reor, ref_noreor, side = primary(a.cohort, a.pid)
    if ref_reor is None:
        sys.exit("the patient has no valid contralateral index: choose another")
    rows, ok = [], True
    for tag in ("x", "y", "z"):
        q, made = make_pseudo(a.cohort, a.pid, tag, rot(tag, DEG))
        for script in ("11_tensor_register.py", "12_measure.py"):
            subprocess.run([sys.executable, os.path.join(HERE, script), "--cohort", a.cohort, "--pid", q], check=True)
        reor, noreor, side_q = primary(a.cohort, q)
        d_reor = None if reor is None else 100 * (reor / ref_reor - 1)
        d_noreor = None if noreor is None else 100 * (noreor / ref_noreor - 1)
        passed = d_reor is not None and abs(d_reor) < 2.0 and side_q == side
        ok &= passed
        rows.append(dict(axis=tag, reoriented=reor, change_reoriented_pct=d_reor, not_reoriented=noreor,
                         change_not_reoriented_pct=d_noreor, same_tumour_side=side_q == side, passed=passed))
        fmt = lambda v: "invalid" if v is None else f"{v:+.2f}%"
        print(f"rotation about {tag}: reoriented {fmt(d_reor)}   not reoriented {fmt(d_noreor)}   "
              f"{'PASS' if passed else 'FAIL'}", flush=True)
        if not a.keep:
            for d in made + [subject_paths(a.cohort, q)["out"]]:
                shutil.rmtree(d, ignore_errors=True)
    out = os.path.join(DATA_ROOT, a.cohort, "meta", "rotation_test.json")
    write_json(out, dict(cohort=a.cohort, degrees=DEG, reference_reoriented=ref_reor,
                         reference_not_reoriented=ref_noreor, tests=rows, passed=bool(ok)))
    print("ROTATION TEST", "PASSED" if ok else "FAILED", "->", out)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

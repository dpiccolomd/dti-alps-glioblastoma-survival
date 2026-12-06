#!/usr/bin/env python
import argparse
import json
import os
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np

from alps_lib import CENTRES, subject_paths


def colour_fa(tensor_slice, fa_slice):
    t = tensor_slice.astype(np.float64)
    m = np.zeros(t.shape[:2] + (3, 3))
    m[..., 0, 0], m[..., 0, 1], m[..., 0, 2] = t[..., 0], t[..., 1], t[..., 2]
    m[..., 1, 0], m[..., 1, 1], m[..., 1, 2] = t[..., 1], t[..., 3], t[..., 4]
    m[..., 2, 0], m[..., 2, 1], m[..., 2, 2] = t[..., 2], t[..., 4], t[..., 5]
    w, v = np.linalg.eigh(m)
    v1 = np.abs(v[..., :, 2])
    return np.clip(v1 * np.clip(fa_slice, 0, 1)[..., None] * 1.6, 0, 1)


def alignment_slices(p, d):
    moved = os.path.join(d, "dti_FA_in_struct.nii.gz")
    if not os.path.exists(moved):
        subprocess.run(["flirt", "-in", os.path.join(d, "dti_FA"), "-ref", p["fa_released"], "-applyxfm", "-init",
                        os.path.join(d, "fa2struct.mat"), "-out", moved], check=True, capture_output=True)
    load = lambda path: np.asarray(nib.as_closest_canonical(nib.load(path)).dataobj, dtype=np.float32)
    rel, mov, seg = load(p["fa_released"]), load(moved), load(p["seg"]) > 0
    k = int(round(float(np.nonzero(seg)[2].mean()))) if seg.any() else rel.shape[2] // 2
    return rel[::-1, :, k], mov[::-1, :, k], seg[::-1, :, k]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--pid", required=True)
    a = ap.parse_args()
    p = subject_paths(a.cohort, a.pid)
    d = p["out"]
    f = lambda n: os.path.join(d, n + ".nii.gz")
    meas = json.load(open(os.path.join(d, "measures.json")))
    fa = nib.load(f("FA_tpl")).get_fdata(dtype=np.float32)
    les = nib.load(f("lesion_tpl")).get_fdata(dtype=np.float32) > 0
    ten = nib.load(f("tensor_tpl_reoriented")).dataobj

    fig, grid = plt.subplots(2, 2, figsize=(11, 12.2), facecolor="black")
    axes = grid[0]
    for ax, (k, title) in zip(axes, ((99, "ALPS slice (z = +27 mm)"), (107, "control slice (z = +35 mm)"))):
        rgb = colour_fa(np.asarray(ten[:, :, k, :]), fa[:, :, k])
        ax.imshow(np.transpose(rgb, (1, 0, 2)), origin="lower", interpolation="nearest")
        if les[:, :, k].any():
            ax.contour(les[:, :, k].T.astype(float), levels=[0.5], colors="yellow", linewidths=0.8)
        sets = (("alps", 2.5, "white"), ("alps", 5.0, "white")) if k == 99 else (("ctrl", 2.5, "cyan"),)
        for setname, r, col in sets:
            for name, c in CENTRES[setname].items():
                s = meas["spheres"][f"{setname}_r{r}_{name}"]
                ok = s["valid"]
                ax.add_patch(plt.Circle((c[0], c[1]), r, fill=False, lw=1.1 if r == 2.5 else 0.7,
                                        ls=("-" if r == 2.5 else "--") if ok else ":", color=col if ok else "red"))
        ax.set_xlim(20, 162)
        ax.set_ylim(40, 190)
        ax.set_title(title, color="white", fontsize=11)
        ax.text(24, 44, "R", color="white", fontsize=12)
        ax.text(154, 44, "L", color="white", fontsize=12)
        ax.axis("off")
    t = meas["tumour"]
    done = json.load(open(os.path.join(d, "register.done.json")))
    rel, mov, seg = alignment_slices(p, d)
    for ax, img, title in ((grid[1][0], rel, "released FA, providers' tumour outline"),
                           (grid[1][1], mov, f"this pipeline's FA moved by the alignment (r = {done['alignment_correlation']:.2f})")):
        ax.imshow(img.T, origin="lower", cmap="gray", vmin=0, vmax=0.8, interpolation="nearest")
        if seg.any():
            ax.contour(seg.T.astype(float), levels=[0.5], colors="yellow", linewidths=0.8)
        ax.set_title(title, color="white", fontsize=11)
        ax.text(0.03, 0.03, "R", color="white", fontsize=12, transform=ax.transAxes)
        ax.text(0.94, 0.03, "L", color="white", fontsize=12, transform=ax.transAxes)
        ax.axis("off")
    fig.suptitle(f"tumour side {t['side']} (segmentation's own space: {t.get('side_segmentation_space', '?')}, "
                 f"{t.get('side_check', 'not checked')})  lateralised {t['lateralised']}  "
                 f"contralateral core {t['contralateral_core']}  registration r = "
                 f"{meas['registration_fa_correlation_contralateral']:.2f}", color="white", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "qc.png"), dpi=110, facecolor="black")
    plt.close(fig)


if __name__ == "__main__":
    main()

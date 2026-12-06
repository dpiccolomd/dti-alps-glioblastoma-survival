#!/usr/bin/env python
import argparse
import os
import sys

import nibabel as nib
import numpy as np
from scipy import ndimage as ndi

from alps_lib import (CENTRES, CONTRA_CORE_VOXELS, CORE_LABELS, EDEMA_LABEL, FA_MIN, LATERALISED, MEASURE_VERSION,
                      MIDLINE_I, MIN_AXIS_COMPONENT, MIN_RETAINED, RADII, TEMPLATE, sphere_index, subject_paths,
                      write_json)

XX, XY, XZ, YY, YZ, ZZ = range(6)


def principal_axis_component(mean_elements, axis):
    t = mean_elements
    m = np.array([[t[XX], t[XY], t[XZ]], [t[XY], t[YY], t[YZ]], [t[XZ], t[YZ], t[ZZ]]], float)
    w, v = np.linalg.eigh(m)
    return float(abs(v[axis, int(np.argmax(w))]))


def measure_sphere(centre, radius, kind, fa, md, lesion, dist, reor, noreor):
    idx = sphere_index(centre, radius)
    keep = (fa[idx] >= FA_MIN) & (lesion[idx] == 0)
    out = {"n_voxels": int(keep.size), "n_retained": int(keep.sum()), "retained_fraction": float(keep.mean()),
           "min_distance_to_lesion_mm": float(dist[idx].min())}
    if keep.sum() == 0:
        out.update(valid=False, axis_component=None)
        return out
    sel = tuple(i[keep] for i in idx)
    mean_reor = reor[sel].mean(0)
    mean_noreor = noreor[sel].mean(0)
    axis = 2 if kind == "proj" else 1
    comp = principal_axis_component(mean_reor, axis)
    out.update(
        axis_component=comp,
        valid=bool(out["retained_fraction"] >= MIN_RETAINED and comp >= MIN_AXIS_COMPONENT),
        mean_FA=float(fa[sel].mean()), mean_MD=float(md[sel].mean()),
        reoriented={"Dxx": float(mean_reor[XX]), "Dyy": float(mean_reor[YY]), "Dzz": float(mean_reor[ZZ])},
        notreoriented={"Dxx": float(mean_noreor[XX]), "Dyy": float(mean_noreor[YY]), "Dzz": float(mean_noreor[ZZ])},
    )
    return out


def index(proj, assoc, frame):
    if not (proj["valid"] and assoc["valid"]):
        return None
    return (proj[frame]["Dxx"] + assoc[frame]["Dxx"]) / (proj[frame]["Dyy"] + assoc[frame]["Dzz"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["UCSF-PDGM", "UPENN-GBM"])
    ap.add_argument("--pid", required=True)
    a = ap.parse_args()
    p = subject_paths(a.cohort, a.pid)
    d = p["out"]
    f = lambda name: os.path.join(d, name + ".nii.gz")
    if not os.path.exists(os.path.join(d, "register.done.json")):
        sys.exit("registration not done")

    fa = nib.load(f("FA_tpl")).get_fdata(dtype=np.float32)
    md = nib.load(f("MD_tpl")).get_fdata(dtype=np.float32)
    lesion = np.rint(nib.load(f("lesion_tpl")).get_fdata(dtype=np.float32)).astype(np.int16)
    reor = nib.load(f("tensor_tpl_reoriented")).get_fdata(dtype=np.float32)
    noreor = nib.load(f("tensor_tpl_notreoriented")).get_fdata(dtype=np.float32)
    tpl = nib.load(TEMPLATE)
    assert fa.shape == tpl.shape == lesion.shape and reor.shape[3] == 6 and noreor.shape[3] == 6

    les = lesion > 0
    core = np.isin(lesion, CORE_LABELS)
    n_left = int(les[MIDLINE_I + 1:].sum())
    n_right = int(les[:MIDLINE_I].sum())
    side = "L" if n_left > n_right else "R"
    lateral_fraction = max(n_left, n_right) / max(int(les.sum()), 1)
    contra = core.copy()
    if side == "L":
        contra[MIDLINE_I:] = False
    else:
        contra[:MIDLINE_I + 1] = False
    lab, n_comp = ndi.label(contra, structure=np.ones((3, 3, 3)))
    largest_contra = int(np.bincount(lab.ravel())[1:].max()) if n_comp else 0
    dist = ndi.distance_transform_edt(~les).astype(np.float32) if les.any() else np.full(les.shape, np.inf, np.float32)

    seg_img = nib.load(p["seg"])
    seg = np.rint(seg_img.get_fdata(dtype=np.float32)).astype(np.int16)
    voxel_ml = float(np.prod(seg_img.header.get_zooms()[:3])) / 1000.0
    tumour = dict(
        labels_present=sorted(int(x) for x in np.unique(seg) if x > 0),
        core_volume_ml=float(np.isin(seg, CORE_LABELS).sum() * voxel_ml),
        edema_volume_ml=float((seg == EDEMA_LABEL).sum() * voxel_ml),
        enhancing_volume_ml=float((seg == 4).sum() * voxel_ml),
        whole_volume_ml=float((seg > 0).sum() * voxel_ml),
        side=side, lateral_fraction=float(lateral_fraction), lateralised=bool(lateral_fraction >= 0.80),
        lesion_voxels_template=int(les.sum()),
        lesion_voxels_midline_column=int(les.sum()) - n_left - n_right,
        largest_contralateral_core_component_voxels=largest_contra,
        contralateral_core=bool(largest_contra >= CONTRA_CORE_VOXELS),
        segmentation=p["seg_source"],
    )

    rel_img = nib.load(p["fa_released"])
    brain = np.asarray(rel_img.dataobj, dtype=np.float32) > 0
    x_brain = float(nib.affines.apply_affine(rel_img.affine, np.array(np.nonzero(brain)).T)[:, 0].mean())
    x_lesion = nib.affines.apply_affine(seg_img.affine, np.array(np.nonzero(seg > 0)).T)[:, 0]
    share_right = float((x_lesion > x_brain).mean()) if x_lesion.size else float("nan")
    side_seg = "R" if share_right > 0.5 else "L"
    lateral_seg = max(share_right, 1.0 - share_right)
    if side_seg == side:
        side_check = "agrees"
    elif lateral_seg >= LATERALISED:
        side_check = "disagrees"
    else:
        side_check = "not decisive: lesion on both sides in the segmentation's space"
    tumour.update(side_segmentation_space=side_seg, lateral_fraction_segmentation_space=float(lateral_seg),
                  side_check=side_check)
    del brain

    spheres = {}
    for setname, radii in (("alps", RADII), ("ctrl", (2.5,))):
        for r in radii:
            for name, centre in CENTRES[setname].items():
                kind = name.split("_")[1]
                spheres[f"{setname}_r{r}_{name}"] = measure_sphere(centre, r, kind, fa, md, lesion, dist, reor, noreor)

    idx = {}
    for setname, radii in (("alps", RADII), ("ctrl", (2.5,))):
        for r in radii:
            for hemi in ("L", "R"):
                pr, asn = spheres[f"{setname}_r{r}_{hemi}_proj"], spheres[f"{setname}_r{r}_{hemi}_assoc"]
                for frame in ("reoriented", "notreoriented"):
                    idx[f"{setname}_r{r}_{hemi}_{frame}"] = index(pr, asn, frame)

    t = tpl.get_fdata(dtype=np.float32)
    t = t / (t.max() if t.max() > 1.5 else 1.0)
    hemi_mask = np.zeros(t.shape, bool)
    if side == "L":
        hemi_mask[:MIDLINE_I] = True
    else:
        hemi_mask[MIDLINE_I + 1:] = True
    m = hemi_mask & (t > 0.2)
    reg_corr = float(np.corrcoef(t[m], fa[m])[0, 1])

    write_json(os.path.join(d, "measures.json"),
               dict(cohort=a.cohort, measure_version=MEASURE_VERSION, tumour=tumour, spheres=spheres, index=idx,
                    registration_fa_correlation_contralateral=reg_corr))


if __name__ == "__main__":
    main()

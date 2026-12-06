#!/usr/bin/env python3

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy import ndimage

import dipy
from dipy.core.gradients import gradient_table
from dipy.reconst import dti

DATA = Path(os.environ["DATA_ROOT"])
FSLDIR = Path(os.environ["FSLDIR"])
TEMPLATE = FSLDIR / "data/atlases/JHU/JHU-ICBM-FA-1mm.nii.gz"

FA_MIN = 0.20
MIN_RETAINED = 0.50
MIN_AXIS_COMPONENT = 0.866
MIDLINE_COLUMN = 90
LATERALISED = 0.80
CORE_COMPONENT_MIN = 1000
CORE_LABELS = (1, 4)
OEDEMA_LABEL = 2
ENHANCING_LABEL = 4

CENTRES = {
    "alps": {
        "proj": {"left": (116, 110, 99), "right": (64, 110, 99)},
        "assoc": {"left": (128, 110, 99), "right": (52, 110, 99)},
    },
    "control": {
        "proj": {"left": (113, 105, 107), "right": (67, 106, 107)},
        "assoc": {"left": (122, 107, 107), "right": (57, 108, 107)},
    },
}
RADII = {"alps": (2.5, 5.0), "control": (2.5,)}
EXPECTED_AXIS = {"proj": 2, "assoc": 1}
SIDES = ("left", "right")
FRAMES = ("reoriented", "notreoriented")


def cohort_paths(cohort, pid):
    d = DATA / cohort
    der = d / "derivatives" / pid
    p = {"der": der, "mask": der / "b0_brain_mask.nii.gz",
         "lesion": der / "lesion_native.nii.gz",
         "warp": der / "fa2tpl_warp.nii.gz", "ref": der / "dti_FA.nii.gz",
         "out": d / "independent" / f"{pid}.json"}
    if cohort == "UCSF-PDGM":
        raw = d / "raw" / pid
        p["dwi"] = raw / f"{pid}_DTI_eddy_noreg.nii.gz"
        p["bvec"] = raw / f"{pid}_DTI_eddy.eddy_rotated_bvecs"
        p["bval"] = d / "meta/bval_v4/UCSF-PDGM_DTI.bval"
        p["seg"] = raw / f"{pid}_tumor_segmentation.nii.gz"
    elif cohort == "UPENN-GBM":
        pre = d / "preproc" / pid
        p["dwi"] = pre / "dwi_eddy.nii.gz"
        p["bvec"] = pre / "dwi_eddy.eddy_rotated_bvecs"
        p["bval"] = pre / "dwi.bval"
        nt = d / "nifti_tcia" / pid
        seg = nt / f"{pid}_11_segm.nii.gz"
        p["seg"] = seg if seg.exists() else nt / f"{pid}_11_automated_approx_segm.nii.gz"
    else:
        raise SystemExit(f"unknown cohort {cohort}")
    return p


def inputs_ready(p):
    keys = ("dwi", "bvec", "bval", "mask", "lesion", "warp", "ref", "seg")
    if not all(Path(p[k]).exists() for k in keys):
        return False
    newest = max(Path(p[k]).stat().st_mtime for k in ("mask", "lesion", "warp", "ref"))
    return time.time() - newest > 120


def sphere_offsets(r):
    n = int(np.ceil(r))
    g = np.mgrid[-n:n + 1, -n:n + 1, -n:n + 1].reshape(3, -1).T
    return g[(g ** 2).sum(1) <= r * r + 1e-9]


def direction_cosines(affine):
    u, _, vt = np.linalg.svd(affine[:3, :3])
    return u @ vt


def native_coords_in_template(ref_img, warp, workdir):
    workdir.mkdir(parents=True, exist_ok=True)
    shape = ref_img.shape[:3]
    grid = np.stack(np.meshgrid(*[np.arange(s, dtype=np.float32) for s in shape],
                                indexing="ij"), axis=-1)
    hdr = ref_img.header.copy()
    hdr.set_data_dtype(np.float32)
    img = nib.Nifti1Image(grid, ref_img.affine, header=hdr)
    img.set_sform(ref_img.get_sform(), int(ref_img.header["sform_code"]))
    img.set_qform(ref_img.get_qform(), int(ref_img.header["qform_code"]))
    cin, cout = workdir / "coords_native.nii", workdir / "coords_tpl.nii"
    nib.save(img, cin)
    env = dict(os.environ, FSLOUTPUTTYPE="NIFTI")
    subprocess.run(["applywarp", f"--ref={TEMPLATE}", f"--in={cin}", f"--warp={warp}",
                    f"--out={cout}", "--interp=trilinear", "--datatype=float"],
                   check=True, env=env)
    coords = np.asarray(nib.load(cout).dataobj, dtype=np.float64)
    return coords, inside_native_fov(coords, shape)


def inside_native_fov(coords, shape):
    n = np.array(shape, float)
    return np.all((coords > 1e-4) & (coords < n - 1 - 1e-4), axis=-1)


def jacobian_native_to_template(coords, inside, vox, aff_native, aff_tpl):
    i0 = inside[vox[:, 0], vox[:, 1], vox[:, 2]]
    c0 = coords[vox[:, 0], vox[:, 1], vox[:, 2]]
    jv = np.full((len(vox), 3, 3), np.nan)
    for a in range(3):
        e = np.zeros(3, int)
        e[a] = 1
        p, m = vox + e, vox - e
        cp, cm = coords[p[:, 0], p[:, 1], p[:, 2]], coords[m[:, 0], m[:, 1], m[:, 2]]
        ip, im = inside[p[:, 0], p[:, 1], p[:, 2]], inside[m[:, 0], m[:, 1], m[:, 2]]
        d = np.full((len(vox), 3), np.nan)
        both = i0 & ip & im
        d[both] = (cp[both] - cm[both]) / 2.0
        fwd = i0 & ip & ~im
        d[fwd] = cp[fwd] - c0[fwd]
        bwd = i0 & im & ~ip
        d[bwd] = c0[bwd] - cm[bwd]
        jv[:, :, a] = d
    Ln, Lt_inv = aff_native[:3, :3], np.linalg.inv(aff_tpl[:3, :3])
    jt_world = Ln @ jv @ Lt_inv
    F = np.full(jt_world.shape, np.nan)
    ok = np.isfinite(jt_world).all(axis=(1, 2))
    ok[ok] = np.linalg.det(jt_world[ok]) > 1e-9
    F[ok] = np.linalg.inv(jt_world[ok])
    return F


def ppd_rotate(D, F):
    w, V = np.linalg.eigh(D)
    lam = w[:, ::-1]
    e1, e2 = V[:, :, 2], V[:, :, 1]
    n1 = np.einsum("nij,nj->ni", F, e1)
    n1 /= np.linalg.norm(n1, axis=1, keepdims=True)
    f2 = np.einsum("nij,nj->ni", F, e2)
    n2 = f2 - np.sum(n1 * f2, axis=1, keepdims=True) * n1
    n2 /= np.linalg.norm(n2, axis=1, keepdims=True)
    n3 = np.cross(n1, n2)
    out = (lam[:, 0, None, None] * n1[:, :, None] * n1[:, None, :]
           + lam[:, 1, None, None] * n2[:, :, None] * n2[:, None, :]
           + lam[:, 2, None, None] * n3[:, :, None] * n3[:, None, :])
    zero = np.abs(D).reshape(len(D), -1).max(1) == 0
    out[zero] = 0.0
    return out


def fsl_bvecs_to_voxel_frame(bvecs, affine):
    b = np.array(bvecs, dtype=np.float64).T.copy()
    if np.linalg.det(affine[:3, :3]) > 0:
        b[:, 0] *= -1.0
    return b


def low_signal_rule(S, gtab):
    first = np.where(S <= 0, 1.0, S)
    fit1 = dti.TensorModel(gtab, fit_method="OLS", return_S0_hat=True).fit(first)
    s0 = np.asarray(fit1.S0_hat, dtype=np.float64).reshape(-1)
    low = s0 < S.mean(axis=1)
    s0 = np.where(low, S.max(axis=1), s0)
    floor = 0.01 * s0[:, None]
    return np.where(S < floor, floor, S), int(low.sum())


def fit_box(dwi_img, gtab, mask, lo, hi):
    sl = tuple(slice(int(a), int(b)) for a, b in zip(lo, hi))
    data = np.asarray(dwi_img.dataobj[sl + (slice(None),)], dtype=np.float64)
    m = mask[sl] > 0
    shp = data.shape[:3]
    D = np.zeros(shp + (3, 3))
    FA = np.zeros(shp)
    MD = np.zeros(shp)
    nonpd = np.zeros(shp, bool)
    if m.any():
        prepared, _ = low_signal_rule(data[m], gtab)
        fit = dti.TensorModel(gtab, fit_method="OLS").fit(prepared)
        D[m] = fit.quadratic_form
        FA[m] = np.nan_to_num(fit.fa)
        MD[m] = fit.md
        nonpd[m] = fit.evals.min(axis=1) <= 1e-9
    return D, FA, MD, nonpd


def trilinear(vol, pos):
    if vol.ndim == 3:
        return ndimage.map_coordinates(vol, pos.T, order=1, mode="constant", cval=0.0)
    flat = vol.reshape(vol.shape[:3] + (-1,))
    out = np.stack([ndimage.map_coordinates(flat[..., c], pos.T, order=1,
                                            mode="constant", cval=0.0)
                    for c in range(flat.shape[-1])], axis=-1)
    return out.reshape((len(pos),) + vol.shape[3:])


def sample_tensors(tpl_vox, coords, inside, dwi_img, gtab, mask, aff_native, aff_tpl):
    pos = coords[tpl_vox[:, 0], tpl_vox[:, 1], tpl_vox[:, 2]]
    shape = np.array(dwi_img.shape[:3])
    lo = np.maximum(np.floor(pos.min(0)).astype(int) - 1, 0)
    hi = np.minimum(np.ceil(pos.max(0)).astype(int) + 2, shape)
    D_box, FA_box, MD_box, nonpd_box = fit_box(dwi_img, gtab, mask, lo, hi)
    rel = pos - lo
    D_nat = trilinear(D_box, rel)
    FA = trilinear(FA_box, rel)
    MD = trilinear(MD_box, rel)
    nonpd_near = trilinear(nonpd_box.astype(float), rel) > 0
    R = direction_cosines(aff_native)
    D_world = np.einsum("ij,njk,lk->nil", R, D_nat, R)
    F = jacobian_native_to_template(coords, inside, tpl_vox, aff_native, aff_tpl)
    F_defined = np.isfinite(F).all(axis=(1, 2))
    with np.errstate(invalid="ignore"):
        D_re = ppd_rotate(D_world, F)
    detF = np.full(len(F), np.nan)
    detF[F_defined] = np.linalg.det(F[F_defined])
    return {"pos": pos, "FA": FA, "MD": MD, "D_re": D_re, "D_nat": D_nat,
            "detF": detF, "F_defined": F_defined, "nonpd_near": nonpd_near}


def sphere_list():
    out = []
    for kind, tracts in CENTRES.items():
        for r in RADII[kind]:
            for tract, sides in tracts.items():
                for side, c in sides.items():
                    out.append((kind, r, tract, side, np.array(c)))
    return out


def sphere_name(kind, r, tract, side):
    return f"{kind}_r{r:g}_{tract}_{side}"


def measure_arrays(coords, inside_fov, lesion_tpl, dwi_img, gtab, mask, aff_native, aff_tpl):
    spheres = sphere_list()
    allvox = np.concatenate([c + sphere_offsets(r) for (_, r, _, _, c) in spheres])
    uniq, inv = np.unique(allvox, axis=0, return_inverse=True)
    s = sample_tensors(uniq, coords, inside_fov, dwi_img, gtab, mask, aff_native, aff_tpl)
    lab = lesion_tpl[uniq[:, 0], uniq[:, 1], uniq[:, 2]]
    inside = inside_fov[uniq[:, 0], uniq[:, 1], uniq[:, 2]]
    dist = ndimage.distance_transform_edt(lesion_tpl == 0) if (lesion_tpl > 0).any() else None

    res, start = {}, 0
    for kind, r, tract, side, c in spheres:
        vox = c + sphere_offsets(r)
        idx = inv.reshape(-1)[start:start + len(vox)]
        start += len(vox)
        keep = (s["FA"][idx] >= FA_MIN) & (lab[idx] == 0)
        nk = int(keep.sum())
        n_undef = int((keep & ~s["F_defined"][idx]).sum())
        detF = s["detF"][idx][s["F_defined"][idx]]
        rec = {"n_voxels": int(len(vox)), "n_retained": nk,
               "retained_fraction": nk / len(vox),
               "n_lesion_voxels": int((lab[idx] > 0).sum()),
               "all_inside_native_fov": bool(inside[idx].all()),
               "n_voxels_jacobian_undefined": int((~s["F_defined"][idx]).sum()),
               "n_retained_jacobian_undefined": n_undef,
               "min_detF": float(detF.min()) if len(detF) else None,
               "n_retained_near_nonpd_fit": int(s["nonpd_near"][idx][keep].sum()),
               "distance_to_lesion_mm": (None if dist is None
                                         else float(dist[vox[:, 0], vox[:, 1], vox[:, 2]].min()))}
        if nk > 0 and n_undef == 0:
            Dm = s["D_re"][idx][keep].mean(0)
            w, V = np.linalg.eigh(Dm)
            v1 = V[:, 2]
            comp = float(abs(v1[EXPECTED_AXIS[tract]]))
            rec["principal_component_expected_axis"] = comp
            rec["principal_eigenvector_tpl_world"] = [float(x) for x in v1]
            rec["valid"] = bool(nk / len(vox) >= MIN_RETAINED and comp >= MIN_AXIS_COMPONENT)
        else:
            rec["principal_component_expected_axis"] = None
            rec["valid"] = False
        if nk > 0:
            rec["FA_mean"] = float(s["FA"][idx][keep].mean())
            rec["MD_mean"] = float(s["MD"][idx][keep].mean())
        else:
            rec["FA_mean"] = rec["MD_mean"] = None
        for frame, key, defined in (("reoriented", "D_re", nk > 0 and n_undef == 0),
                                    ("notreoriented", "D_nat", nk > 0)):
            if defined:
                Dk = s[key][idx][keep].mean(0)
                rec[frame] = {"Dxx": float(Dk[0, 0]), "Dyy": float(Dk[1, 1]),
                              "Dzz": float(Dk[2, 2])}
            else:
                rec[frame] = None
        res[sphere_name(kind, r, tract, side)] = rec
    return res


def indices_from_spheres(sph, tumour_side):
    out = {}
    for kind in CENTRES:
        for r in RADII[kind]:
            for frame in FRAMES:
                hem = {}
                for side in SIDES:
                    p = sph[sphere_name(kind, r, "proj", side)]
                    a = sph[sphere_name(kind, r, "assoc", side)]
                    if p["valid"] and a["valid"]:
                        hem[side] = ((p[frame]["Dxx"] + a[frame]["Dxx"])
                                     / (p[frame]["Dyy"] + a[frame]["Dzz"]))
                    else:
                        hem[side] = None
                contra = None
                if tumour_side in SIDES:
                    contra = hem["right" if tumour_side == "left" else "left"]
                bil = (None if hem["left"] is None or hem["right"] is None
                       else (hem["left"] + hem["right"]) / 2.0)
                out[f"{kind}_r{r:g}_{frame}"] = {
                    "left": hem["left"], "right": hem["right"],
                    "contralateral": contra, "bilateral": bil}
    return out


def tumour_measures(lesion_tpl, seg_img):
    les = lesion_tpl > 0
    cols = np.arange(lesion_tpl.shape[0])[:, None, None]
    left_m, right_m = cols > MIDLINE_COLUMN, cols < MIDLINE_COLUMN
    n_tot = int(les.sum())
    n_left, n_right = int((les & left_m).sum()), int((les & right_m).sum())
    t = {"n_lesion_voxels_tpl": n_tot, "n_left": n_left, "n_right": n_right,
         "n_midline_column": n_tot - n_left - n_right}
    if n_tot == 0:
        t.update(side=None, lateral_fraction=None, lateralised=None,
                 contralateral_core=None, largest_contralateral_core_component=None)
    else:
        side = "left" if n_left > n_right else ("right" if n_right > n_left else None)
        t["side"] = side
        frac = max(n_left, n_right) / n_tot
        t["lateral_fraction"] = frac
        t["lateralised"] = bool(frac >= LATERALISED) if side else False
        if side:
            other = right_m if side == "left" else left_m
            core = np.isin(lesion_tpl, CORE_LABELS) & other
            lab, n = ndimage.label(core, structure=np.ones((3, 3, 3), int))
            big = int(np.bincount(lab.ravel())[1:].max()) if n else 0
            t["largest_contralateral_core_component"] = big
            t["contralateral_core"] = bool(big >= CORE_COMPONENT_MIN)
        else:
            t["largest_contralateral_core_component"] = None
            t["contralateral_core"] = None
    seg = np.asarray(seg_img.dataobj)
    seg = np.rint(seg).astype(np.int32)
    vml = float(np.prod(seg_img.header.get_zooms()[:3])) / 1000.0
    t["volume_ml"] = {
        "core": float(np.isin(seg, CORE_LABELS).sum() * vml),
        "oedema": float((seg == OEDEMA_LABEL).sum() * vml),
        "enhancing": float((seg == ENHANCING_LABEL).sum() * vml),
        "lesion": float((seg > 0).sum() * vml)}
    t["segmentation_labels_present"] = [int(x) for x in np.unique(seg)]
    return t


def nn_labels(coords, inside_fov, lesion_native):
    shape = np.array(lesion_native.shape)
    ijk = np.rint(coords).astype(np.int64)
    ok = np.all((ijk >= 0) & (ijk < shape), axis=-1)
    out = np.zeros(coords.shape[:3], np.int16)
    q = ijk[ok]
    out[ok] = lesion_native[q[:, 0], q[:, 1], q[:, 2]]
    edge = int(((~inside_fov) & (out > 0)).sum())
    return out, edge


def load_gtab(p, dwi_img):
    bvals = np.loadtxt(p["bval"]).ravel()
    bvecs = np.loadtxt(p["bvec"])
    if bvecs.shape[0] != 3:
        bvecs = bvecs.T
    if dwi_img.shape[3] != len(bvals) or bvecs.shape[1] != len(bvals):
        raise RuntimeError(f"volumes {dwi_img.shape[3]}, bvals {len(bvals)}, "
                           f"bvecs {bvecs.shape[1]}")
    bv = fsl_bvecs_to_voxel_frame(bvecs, dwi_img.affine)
    nrm = np.linalg.norm(bv, axis=1)
    bv[nrm > 0] /= nrm[nrm > 0, None]
    return gradient_table(bvals, bvecs=bv)


def measure_patient(cohort, pid, keep_tmp=False):
    t0 = time.time()
    p = cohort_paths(cohort, pid)
    ref = nib.load(p["ref"])
    dwi = nib.load(p["dwi"])
    if not (np.allclose(dwi.affine, ref.affine, atol=1e-4) and dwi.shape[:3] == ref.shape[:3]):
        raise RuntimeError("diffusion series and native reference grids differ")
    mask = np.asarray(nib.load(p["mask"]).dataobj)
    lesion_native = np.rint(np.asarray(nib.load(p["lesion"]).dataobj)).astype(np.int16)
    if mask.shape != ref.shape[:3] or lesion_native.shape != ref.shape[:3]:
        raise RuntimeError("mask or lesion grid differs from native grid")
    tpl = nib.load(TEMPLATE)
    gtab = load_gtab(p, dwi)
    work = p["out"].parent / f".tmp_{pid}"
    try:
        coords, inside_fov = native_coords_in_template(ref, p["warp"], work)
    finally:
        if not keep_tmp:
            shutil.rmtree(work, ignore_errors=True)
    lesion_tpl, edge = nn_labels(coords, inside_fov, lesion_native)
    tum = tumour_measures(lesion_tpl, nib.load(p["seg"]))
    tum["n_lesion_tpl_voxels_at_native_fov_edge"] = edge
    sph = measure_arrays(coords, inside_fov, lesion_tpl, dwi, gtab, mask, ref.affine, tpl.affine)
    idx = indices_from_spheres(sph, tum["side"])

    dist = {}
    for r in RADII["alps"]:
        def dmin(names):
            v = [sph[n]["distance_to_lesion_mm"] for n in names]
            return None if any(x is None for x in v) else min(v)
        both = [sphere_name("alps", r, t, s) for t in ("proj", "assoc") for s in SIDES]
        dist[f"alps_r{r:g}_bilateral"] = dmin(both)
        if tum["side"] in SIDES:
            cs = "right" if tum["side"] == "left" else "left"
            dist[f"alps_r{r:g}_contralateral"] = dmin(
                [sphere_name("alps", r, t, cs) for t in ("proj", "assoc")])
        else:
            dist[f"alps_r{r:g}_contralateral"] = None
    shape_c = None
    if tum["side"] in SIDES:
        cs = "right" if tum["side"] == "left" else "left"
        ps, as_ = sph[sphere_name("alps", 2.5, "proj", cs)], sph[sphere_name("alps", 2.5, "assoc", cs)]
        if ps["n_retained"] and as_["n_retained"]:
            n1, n2 = ps["n_retained"], as_["n_retained"]
            shape_c = {"FA": (ps["FA_mean"] * n1 + as_["FA_mean"] * n2) / (n1 + n2),
                       "MD": (ps["MD_mean"] * n1 + as_["MD_mean"] * n2) / (n1 + n2)}

    out = {"cohort": cohort, "implementation": "independent (DIPY OLS with the low-signal rule of amendment 3, own PPD rotation)",
           "software": {"python": sys.version.split()[0], "numpy": np.__version__,
                        "nibabel": nib.__version__, "dipy": dipy.__version__},
           "native_det_sign": int(np.sign(np.linalg.det(ref.affine[:3, :3]))),
           "tumour": tum, "spheres": sph, "index": idx,
           "distance_to_lesion_mm": dist, "region_tensor_shape_contralateral": shape_c,
           "seconds": round(time.time() - t0, 1)}
    p["out"].parent.mkdir(parents=True, exist_ok=True)
    tmp = p["out"].with_suffix(".json.part")
    tmp.write_text(json.dumps(out, indent=1))
    tmp.replace(p["out"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", choices=["UCSF-PDGM", "UPENN-GBM"])
    ap.add_argument("--pid")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--keep-tmp", action="store_true")
    a = ap.parse_args()
    if not a.cohort:
        ap.error("--cohort is required")
    if a.pid:
        o = measure_patient(a.cohort, a.pid, a.keep_tmp)
        print(f"done in {o['seconds']} s")
        return
    if a.all:
        der = DATA / a.cohort / "derivatives"
        pids = sorted(x.name for x in der.iterdir() if x.is_dir() and "-rot" not in x.name) if der.exists() else []
        todo = [q for q in pids if not cohort_paths(a.cohort, q)["out"].exists()
                and inputs_ready(cohort_paths(a.cohort, q))]
        print(f"{len(todo)} patients to process")
        nfail = 0
        for k, q in enumerate(todo, 1):
            try:
                o = measure_patient(a.cohort, q)
                print(f"patient {k}/{len(todo)}: {o['seconds']} s", flush=True)
            except Exception as e:
                nfail += 1
                print(f"patient {k}/{len(todo)}: FAILED ({type(e).__name__}: {e})", flush=True)
        sys.exit(1 if nfail else 0)
    ap.error("give --pid or --all")


if __name__ == "__main__":
    main()

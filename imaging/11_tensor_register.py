#!/usr/bin/env python
import argparse
import json
import os
import sys

import nibabel as nib
import numpy as np

from alps_lib import (ALIGNMENT, FLIRT_SEARCH, FNIRT_ARGS, MIN_ALIGNMENT_R, NATIVE_ORIENTATION, TEMPLATE, run,
                      subject_paths, write_json)

AFTER_TENSOR = ("register.done.json", "register.failed.json", "measures.json", "qc.png", "failed.txt",
                "fa2std.mat", "rel2std.mat", "std2std.mat", "fa2struct.mat", "struct2fa.mat", "dti_FA_in_struct.nii.gz",
                "lesion_native.nii.gz", "costmask_native.nii.gz", "fa2tpl_aff.mat", "fa2tpl_warp.nii.gz",
                "FA_tpl.nii.gz", "MD_tpl.nii.gz", "lesion_tpl.nii.gz", "tensor_tpl_reoriented.nii.gz",
                "tensor_tpl_notreoriented.nii.gz")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["UCSF-PDGM", "UPENN-GBM"])
    ap.add_argument("--pid", required=True)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    p = subject_paths(a.cohort, a.pid)
    d = p["out"]
    os.makedirs(d, exist_ok=True)
    done = os.path.join(d, "register.done.json")
    if os.path.exists(done) and not a.force and json.load(open(done)).get("alignment") == ALIGNMENT:
        return
    for stale in AFTER_TENSOR:
        if os.path.exists(os.path.join(d, stale)):
            os.remove(os.path.join(d, stale))
    log = os.path.join(d, "register.log")
    open(log, "w").close()
    for k in ("dwi", "bvec", "bval", "fa_released", "seg"):
        if not os.path.exists(p[k]):
            write_json(os.path.join(d, "register.failed.json"), {"reason": f"missing input: {k}"})
            sys.exit(f"missing input {k}")

    bval = np.loadtxt(p["bval"]).ravel()
    bvec = np.loadtxt(p["bvec"])
    if bvec.shape[0] != 3:
        bvec = bvec.T
    if bvec.shape[1] != bval.size:
        write_json(os.path.join(d, "register.failed.json"), {"reason": "gradient table and b-values differ in length"})
        sys.exit("gradient table length mismatch")
    b0_index = int(np.argmin(bval))
    f = lambda name: os.path.join(d, name)
    native_orientation = "".join(nib.aff2axcodes(nib.load(p["dwi"]).affine))
    if native_orientation != NATIVE_ORIENTATION:
        write_json(os.path.join(d, "register.failed.json"),
                   {"reason": "diffusion scan not stored in the order of the template", "native_orientation": native_orientation})
        sys.exit(f"diffusion scan stored {native_orientation}, not {NATIVE_ORIENTATION}")

    run(["fslroi", p["dwi"], f("b0"), b0_index, 1], log)
    run(["bet", f("b0"), f("b0_brain"), "-m", "-f", "0.3"], log)
    run(["dtifit", "-k", p["dwi"], "-o", f("dti"), "-m", f("b0_brain_mask"), "-r", p["bvec"], "-b", p["bval"],
         "--save_tensor"], log)

    run(["fslreorient2std", "-m", f("fa2std.mat"), f("dti_FA"), f("dti_FA_std")], log)
    run(["fslreorient2std", "-m", f("rel2std.mat"), p["fa_released"], f("released_FA_std")], log)
    run(["flirt", "-in", f("dti_FA_std"), "-ref", f("released_FA_std"), "-omat", f("std2std.mat")] + FLIRT_SEARCH, log)
    run(["convert_xfm", "-omat", f("std2rel.mat"), "-inverse", f("rel2std.mat")], log)
    run(["convert_xfm", "-omat", f("fa2relstd.mat"), "-concat", f("std2std.mat"), f("fa2std.mat")], log)
    run(["convert_xfm", "-omat", f("fa2struct.mat"), "-concat", f("std2rel.mat"), f("fa2relstd.mat")], log)
    run(["flirt", "-in", f("dti_FA"), "-ref", p["fa_released"], "-applyxfm", "-init", f("fa2struct.mat"),
         "-out", f("dti_FA_in_struct")], log)
    released = np.asarray(nib.load(p["fa_released"]).dataobj, dtype=np.float32)
    moved = np.asarray(nib.load(f("dti_FA_in_struct.nii.gz")).dataobj, dtype=np.float32)
    both = (released > 0) & (moved > 0)
    align_r = float(np.corrcoef(moved[both], released[both])[0, 1]) if both.sum() > 1000 else float("nan")
    del released, moved, both
    if not align_r >= MIN_ALIGNMENT_R:
        write_json(os.path.join(d, "register.failed.json"),
                   {"reason": "alignment with the released FA failed", "alignment_correlation": align_r})
        sys.exit(f"alignment with the released FA failed (correlation {align_r:.2f})")
    run(["convert_xfm", "-omat", f("struct2fa.mat"), "-inverse", f("fa2struct.mat")], log)
    run(["flirt", "-in", p["seg"], "-ref", f("dti_FA"), "-applyxfm", "-init", f("struct2fa.mat"),
         "-interp", "nearestneighbour", "-out", f("lesion_native")], log)

    run(["fslmaths", f("lesion_native"), "-bin", "-dilM", "-dilM", "-binv", f("costmask_native"), "-odt", "char"], log)
    run(["flirt", "-in", f("dti_FA"), "-ref", TEMPLATE, "-omat", f("fa2tpl_aff.mat"),
         "-inweight", f("costmask_native")] + FLIRT_SEARCH, log)
    run(["fnirt", f"--in={f('dti_FA')}", f"--ref={TEMPLATE}", f"--aff={f('fa2tpl_aff.mat')}",
         f"--inmask={f('costmask_native')}", f"--cout={f('fa2tpl_warp')}"] + FNIRT_ARGS, log)

    for name in ("FA", "MD"):
        run(["applywarp", f"--in={f('dti_' + name)}", f"--ref={TEMPLATE}", f"--warp={f('fa2tpl_warp')}",
             f"--out={f(name + '_tpl')}", "--interp=trilinear"], log)
    run(["applywarp", f"--in={f('lesion_native')}", f"--ref={TEMPLATE}", f"--warp={f('fa2tpl_warp')}",
         f"--out={f('lesion_tpl')}", "--interp=nn"], log)
    run(["vecreg", "-i", f("dti_tensor"), "-r", TEMPLATE, "-o", f("tensor_tpl_reoriented"), "-w", f("fa2tpl_warp")], log)
    run(["applywarp", f"--in={f('dti_tensor')}", f"--ref={TEMPLATE}", f"--warp={f('fa2tpl_warp')}",
         f"--out={f('tensor_tpl_notreoriented')}", "--interp=trilinear"], log)

    for tmp in ("b0_brain.nii.gz", "dti_V2.nii.gz", "dti_V3.nii.gz", "dti_S0.nii.gz",
                "dti_FA_std.nii.gz", "released_FA_std.nii.gz", "fa2relstd.mat", "std2rel.mat"):
        if os.path.exists(f(tmp)):
            os.remove(f(tmp))
    write_json(done, {"volumes": int(bval.size), "b0_index": b0_index, "bvals": sorted(set(int(round(b)) for b in bval)),
                      "segmentation": p["seg_source"], "alignment": ALIGNMENT, "alignment_correlation": align_r,
                      "native_orientation": native_orientation})


if __name__ == "__main__":
    main()

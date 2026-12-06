#!/usr/bin/env python
import argparse
import glob
import json
import os
import shutil
import sys
import zipfile

import numpy as np

from alps_lib import DATA_ROOT, run, write_json

COHORT = os.path.join(DATA_ROOT, "UPENN-GBM")


JPEG2000_LOSSLESS = "1.2.840.10008.1.2.4.90"


def decode_jpeg2000(folder):
    import pydicom
    n = 0
    for path in sorted(glob.glob(os.path.join(folder, "*.dcm"))):
        if pydicom.dcmread(path, stop_before_pixels=True).file_meta.TransferSyntaxUID != JPEG2000_LOSSLESS:
            continue
        ds = pydicom.dcmread(path)
        ds.decompress(decoding_plugin="pillow", generate_instance_uid=False)
        ds.save_as(path)
        n += 1
    return n


def unique_directions(bvec, tol=1e-2):
    u = []
    for v in bvec:
        if not any(abs(abs(float(v @ w)) - 1) < tol for w in u):
            u.append(v)
    return len(u)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pid", required=True)
    ap.add_argument("--pe", default="header", choices=["header", "i", "j"])
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    d = os.path.join(COHORT, "preproc", a.pid)
    os.makedirs(d, exist_ok=True)
    proto_path = os.path.join(d, "protocol.json")
    if os.path.exists(proto_path) and not a.force:
        return
    log = os.path.join(d, "preproc.log")
    open(log, "w").close()
    f = lambda name: os.path.join(d, name)

    zips = sorted(glob.glob(os.path.join(COHORT, "dicom", a.pid, "series_*.zip")))
    if len(zips) != 1:
        write_json(proto_path, {"eligible": False, "reason": f"{len(zips)} diffusion series found"})
        sys.exit(0)
    dcm = f("dcm")
    shutil.rmtree(dcm, ignore_errors=True)
    with zipfile.ZipFile(zips[0]) as z:
        z.extractall(dcm)
    n_decoded = decode_jpeg2000(dcm)
    for old in glob.glob(f("dwi*")):
        os.remove(old)
    run(["dcm2niix", "-z", "y", "-b", "y", "-ba", "y", "-f", "dwi", "-o", d, dcm], log)
    shutil.rmtree(dcm, ignore_errors=True)
    if not (os.path.exists(f("dwi.nii.gz")) and os.path.exists(f("dwi.bval")) and os.path.exists(f("dwi.bvec"))):
        write_json(proto_path, {"eligible": False, "reason": "no single diffusion volume series with a gradient table"})
        sys.exit(0)

    meta = json.load(open(f("dwi.json")))
    bval = np.loadtxt(f("dwi.bval")).ravel()
    bvec = np.loadtxt(f("dwi.bvec"))
    shells = sorted(set(int(round(b / 50.0) * 50) for b in bval))
    dw = bval > 50
    n_dir = unique_directions(bvec[:, dw].T) if dw.any() else 0
    field = meta.get("MagneticFieldStrength")
    proto = dict(
        volumes=int(bval.size), n_b0=int((~dw).sum()), shells=shells, unique_directions=int(n_dir),
        repeats=(float(dw.sum()) / n_dir if n_dir else None), field_strength=field,
        model=meta.get("ManufacturersModelName"), slice_thickness=meta.get("SliceThickness"),
        echo_time=meta.get("EchoTime"), pe_axis_header=meta.get("PhaseEncodingAxis"),
        total_readout_time=meta.get("TotalReadoutTime"), jpeg2000_files_decoded=n_decoded,
    )
    ok = (shells == [0, 1000] and n_dir == 30 and field is not None and abs(float(field) - 3.0) < 0.2
          and (~dw).sum() >= 1)
    proto["eligible"] = bool(ok)
    if not ok:
        proto["reason"] = "protocol rule not met"
        write_json(proto_path, proto)
        sys.exit(0)

    b0_index = int(np.argmin(bval))
    run(["fslroi", f("dwi"), f("b0_raw"), b0_index, 1], log)
    run(["bet", f("b0_raw"), f("b0_raw_brain"), "-m", "-f", "0.3"], log)
    axis = a.pe if a.pe != "header" else (meta.get("PhaseEncodingAxis") or "j")[0]
    readout = float(meta.get("TotalReadoutTime") or 0.05)
    with open(f("acqparams.txt"), "w") as g:
        g.write(("1 0 0" if axis == "i" else "0 1 0") + f" {readout:.5f}\n")
    with open(f("index.txt"), "w") as g:
        g.write(" ".join(["1"] * bval.size) + "\n")
    eddy = os.environ.get("ALPS_EDDY", "eddy_cpu")
    env = dict(os.environ)
    if os.path.isabs(eddy):
        env["FSLDIR"] = os.path.dirname(os.path.dirname(eddy))
    cmd = [eddy, f"--imain={f('dwi')}", f"--mask={f('b0_raw_brain_mask')}", f"--acqp={f('acqparams.txt')}",
           f"--index={f('index.txt')}", f"--bvecs={f('dwi.bvec')}", f"--bvals={f('dwi.bval')}", "--repol",
           "--data_is_shelled", f"--out={f('dwi_eddy')}"]
    with open(log, "a") as lf:
        lf.write("\n$ " + " ".join(cmd) + "\n")
        lf.flush()
        import subprocess
        if subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env).returncode != 0:
            raise RuntimeError("eddy failed")
    proto["pe_axis_used"] = axis
    proto["eddy_build"] = os.environ.get("ALPS_EDDY_NAME", "eddy_cpu on PATH")
    if not os.path.exists(f("dwi_eddy.nii.gz")):
        proto.update(eligible=False, reason="eddy failed")
    write_json(proto_path, proto)


if __name__ == "__main__":
    main()

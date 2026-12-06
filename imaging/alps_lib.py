import json
import os
import subprocess

import numpy as np

DATA_ROOT = os.environ["DATA_ROOT"]
FSLDIR = os.environ["FSLDIR"]
TEMPLATE = os.path.join(FSLDIR, "data/atlases/JHU/JHU-ICBM-FA-1mm.nii.gz")

CENTRES = {
    "alps": {"L_proj": (116, 110, 99), "R_proj": (64, 110, 99), "L_assoc": (128, 110, 99), "R_assoc": (52, 110, 99)},
    "ctrl": {"L_proj": (113, 105, 107), "R_proj": (67, 106, 107), "L_assoc": (122, 107, 107), "R_assoc": (57, 108, 107)},
}
RADII = (2.5, 5.0)
FA_MIN = 0.20
MIN_RETAINED = 0.50
MIN_AXIS_COMPONENT = 0.866
MIDLINE_I = 90
LATERALISED = 0.80
CONTRA_CORE_VOXELS = 1000
CORE_LABELS = (1, 4)
EDEMA_LABEL = 2
FNIRT_ARGS = ["--imprefm=1", "--impinm=1", "--imprefval=0", "--impinval=0", "--subsamp=8,4,2,2",
              "--miter=5,5,5,5", "--infwhm=12,6,2,2", "--reffwhm=12,6,2,2", "--lambda=300,75,30,30",
              "--estint=1,1,1,0", "--warpres=10,10,10", "--ssqlambda=1", "--regmod=bending_energy",
              "--intmod=global_linear", "--refderiv=0"]
FLIRT_SEARCH = ["-bins", "256", "-cost", "corratio", "-searchrx", "-90", "90", "-searchry", "-90", "90",
                "-searchrz", "-90", "90", "-dof", "12"]
ALIGNMENT = "standard storage order first (amendment 5)"
MIN_ALIGNMENT_R = 0.35
MEASURE_VERSION = "lateral fraction over all lesion voxels (amendment 6, item 1)"
NATIVE_ORIENTATION = "LAS"


def run(cmd, log):
    with open(log, "a") as f:
        f.write("\n$ " + " ".join(str(c) for c in cmd) + "\n")
        f.flush()
        r = subprocess.run([str(c) for c in cmd], stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise RuntimeError(f"command failed ({r.returncode}): {cmd[0]}")


def sphere_offsets(radius):
    n = int(np.floor(radius))
    g = np.mgrid[-n:n + 1, -n:n + 1, -n:n + 1].reshape(3, -1).T
    return g[(g ** 2).sum(1) <= radius ** 2 + 1e-9]


def sphere_index(centre, radius):
    off = sphere_offsets(radius) + np.asarray(centre)
    return off[:, 0], off[:, 1], off[:, 2]


def subject_paths(cohort, pid):
    c = os.path.join(DATA_ROOT, cohort)
    d = os.path.join(c, "derivatives", pid)
    if cohort == "UCSF-PDGM":
        raw = os.path.join(c, "raw", pid)
        return dict(out=d, dwi=f"{raw}/{pid}_DTI_eddy_noreg.nii.gz", bvec=f"{raw}/{pid}_DTI_eddy.eddy_rotated_bvecs",
                    bval=os.path.join(c, "meta", "bval_v4", "UCSF-PDGM_DTI.bval"),
                    fa_released=f"{raw}/{pid}_DTI_eddy_FA.nii.gz", seg=f"{raw}/{pid}_tumor_segmentation.nii.gz",
                    seg_source="provided")
    pre = os.path.join(c, "preproc", pid)
    nii = os.path.join(c, "nifti_tcia", pid)
    manual = f"{nii}/{pid}_11_segm.nii.gz"
    auto = f"{nii}/{pid}_11_automated_approx_segm.nii.gz"
    return dict(out=d, dwi=f"{pre}/dwi_eddy.nii.gz", bvec=f"{pre}/dwi_eddy.eddy_rotated_bvecs", bval=f"{pre}/dwi.bval",
                fa_released=f"{nii}/{pid}_11_DTI_FA.nii.gz", seg=manual if os.path.exists(manual) else auto,
                seg_source="manually corrected" if os.path.exists(manual) else "automated")


def write_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, path)

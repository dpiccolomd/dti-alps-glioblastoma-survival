#!/usr/bin/env python
import argparse
import csv
import json
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np
from matplotlib.patches import Circle, FancyBboxPatch

from alps_lib import CENTRES, DATA_ROOT, FSLDIR, MIDLINE_I, TEMPLATE

COHORTS = ("UCSF-PDGM", "UPENN-GBM")
NAVY, GREY = "#0072B5", "#555555"
MM = 1 / 25.4

ELIGIBILITY_WORDING = (
    (r"^rows in the clinical table$", None),
    (r"^first exam of the patient", None),
    (r"^pre-operative baseline scan", "no pre-operative scan in the release"),
    (r"^adult", "younger than 18 years"),
    (r"^diagnosis 'Glioblastoma, IDH-wildtype'", "not glioblastoma, IDH-wildtype"),
    (r"^IDH column 'wildtype'", "IDH not wild-type"),
    (r"^IDH1 recorded 'Wildtype'", "IDH1 mutated or not determined"),
    (r"^resected \(EOR", "biopsy only or resection not recorded"),
    (r"^resected \(GTR_over90percent", "extent of resection not available"),
)
REASON_WORDING = {
    "scheme not as expected": "diffusion scheme not as expected",
    "no pre-operative diffusion series in the archive": "no pre-operative diffusion series in the archive",
    "tumour side contradicts the providers' segmentation": "tumour side contradicts the providers' segmentation",
    "result of an older pipeline version": "not processed yet",
}


def eligibility_exclusions(rep):
    out, previous = [], rep["n_patients"]
    for label, n in rep["eligibility_flow"]:
        wording = [w for pattern, w in ELIGIBILITY_WORDING if re.search(pattern, label)]
        if len(wording) != 1:
            raise SystemExit(f"eligibility step without a wording: {label!r}")
        if wording[0] is None:
            continue
        if n > previous:
            raise SystemExit(f"eligibility step larger than the one before: {label!r}")
        if previous - n:
            out.append((wording[0], previous - n))
        previous = n
    if rep["n_clin_eligible"] - rep["n_clin_eligible_survival_known"]:
        out.append(("survival not known", rep["n_clin_eligible"] - rep["n_clin_eligible_survival_known"]))
        previous = rep["n_clin_eligible_survival_known"]
    return out, previous


def flow(cohort, allow_incomplete):
    c = os.path.join(DATA_ROOT, cohort)
    rep = json.load(open(os.path.join(c, "clinical", f"clinical_report_{cohort}.json")))
    with open(os.path.join(c, f"exposure_{cohort}.csv")) as f:
        rows = list(csv.DictReader(f))
    reasons = json.load(open(os.path.join(c, "meta", "not_processed_reasons.json")))
    yes = lambda r, k: r.get(k) not in ("", "0", None)

    excl1, eligible = eligibility_exclusions(rep)
    if eligible != len(rows):
        raise SystemExit(f"{cohort}: {eligible} clinically eligible in the sealing report, {len(rows)} rows in the exposure table")
    step2 = [r for r in rows if yes(r, "processed") and yes(r, "protocol_ok")]
    excl2 = {}
    for reason, n in reasons.items():
        w = REASON_WORDING.get(reason, reason)
        excl2[w] = excl2.get(w, 0) + n
    odd = sum(1 for r in rows if yes(r, "processed") and not yes(r, "protocol_ok"))
    if odd:
        excl2["diffusion scheme not as expected"] = excl2.get("diffusion scheme not as expected", 0) + odd
    if sum(excl2.values()) != len(rows) - len(step2):
        raise SystemExit(f"{cohort}: reasons for not processed ({sum(excl2.values())}) do not add up to {len(rows) - len(step2)}")
    incomplete = excl2.get("not processed yet", 0)
    if incomplete and not allow_incomplete:
        raise SystemExit(f"{cohort}: {incomplete} patients not processed yet; run after processing has ended")
    not_lat = [r for r in step2 if not yes(r, "lateralised")]
    core = [r for r in step2 if yes(r, "lateralised") and yes(r, "contralateral_core")]
    step3 = [r for r in step2 if yes(r, "lateralised") and not yes(r, "contralateral_core")]
    step4 = [r for r in step3 if r.get("alps_r25_reor_contra") not in ("", None)]
    if len(step4) != sum(1 for r in rows if yes(r, "primary_population")):
        raise SystemExit(f"{cohort}: the flow ends with {len(step4)} patients, the exposure table has "
                         f"{sum(1 for r in rows if yes(r, 'primary_population'))} in the primary population")
    order = lambda d: sorted(d.items(), key=lambda kv: (kv[0] == "not processed yet", -kv[1], kv[0]))
    return dict(cohort=cohort, incomplete=incomplete, boxes=[
        ("Patients in the public release", rep["n_patients"], excl1),
        ("Clinically eligible", eligible, order(excl2)),
        ("Diffusion series as specified,\nprocessed", len(step2),
         [(k, n) for k, n in (("less than 80% of the tumor on one side", len(not_lat)),
                              ("tumor core in the other hemisphere", len(core))) if n]),
        ("Tumor on one side,\nno contralateral core", len(step3),
         [(k, n) for k, n in (("no valid contralateral index", len(step3) - len(step4)),) if n]),
        ("Primary population", len(step4), []),
    ])


def draw_flow(ax, f, x0):
    n_boxes = len(f["boxes"])
    top, bottom, w, h = 0.85, 0.07, 0.22, 0.105
    ys = np.linspace(top, bottom, n_boxes)
    ax.text(x0 + w / 2, 0.97, f["cohort"], ha="center", va="center", fontsize=9, fontweight="bold")
    for k, (label, n, excl) in enumerate(f["boxes"]):
        y = ys[k]
        last = k == n_boxes - 1
        ax.add_patch(FancyBboxPatch((x0, y - h / 2), w, h, boxstyle="round,pad=0.004,rounding_size=0.012",
                                    fc=NAVY if last else "white", ec=NAVY, lw=0.9, transform=ax.transAxes))
        ax.text(x0 + w / 2, y, f"{label}\nn = {n}", ha="center", va="center", fontsize=7.2, linespacing=1.25,
                color="white" if last else "black", fontweight="bold" if last else "normal")
        if not last:
            ax.annotate("", xy=(x0 + w / 2, ys[k + 1] + h / 2), xytext=(x0 + w / 2, y - h / 2),
                        arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=0.9, shrinkA=0, shrinkB=0))
            if excl:
                ym = (y - h / 2 + ys[k + 1] + h / 2) / 2
                ax.annotate("", xy=(x0 + w / 2 + 0.035, ym), xytext=(x0 + w / 2, ym),
                            arrowprops=dict(arrowstyle="-", color=GREY, lw=0.6))
                ax.text(x0 + w / 2 + 0.04, ym, "\n".join(f"{m}  {text}" for text, m in excl),
                        ha="left", va="center", fontsize=6.3, color=GREY, linespacing=1.2)


def colour_fa(v1, fa):
    return np.clip(np.abs(v1) * np.clip(fa, 0, 1)[..., None] * 2.2, 0, 1)


def draw_slices(axes, case=str):
    tpl = nib.load(TEMPLATE)
    std = os.path.join(FSLDIR, "data", "standard")
    fa_img = nib.load(os.path.join(std, "FSL_HCP1065_FA_1mm.nii.gz"))
    v1_img = nib.load(os.path.join(std, "FSL_HCP1065_V1_1mm.nii.gz"))
    if fa_img.shape != tpl.shape or not np.allclose(fa_img.affine, tpl.affine):
        raise SystemExit("the tensor template and the registration template are not on the same grid")
    fa = np.asarray(fa_img.dataobj, dtype=np.float32)
    v1 = np.asarray(v1_img.dataobj, dtype=np.float32)
    z_mm = lambda k: nib.affines.apply_affine(tpl.affine, (MIDLINE_I, 0, k))[2]
    k_alps = {c[2] for c in CENTRES["alps"].values()}
    k_ctrl = {c[2] for c in CENTRES["ctrl"].values()}
    if len(k_alps) != 1 or len(k_ctrl) != 1:
        raise SystemExit("sphere centres of one set are not on one axial slice")
    k_alps, k_ctrl = k_alps.pop(), k_ctrl.pop()
    j_cor = CENTRES["alps"]["L_proj"][1]

    def circles(ax, setname, radii, colour, plane):
        for name, c in CENTRES[setname].items():
            xy = (c[0], c[1]) if plane == "axial" else (c[0], c[2])
            for r in radii:
                ax.add_patch(Circle(xy, r, fill=False, color=colour, lw=0.9 if r == 2.5 else 0.6,
                                    ls="-" if r == 2.5 else (0, (3, 2))))

    panels = (("B", f"Index slice (z = {z_mm(k_alps):+.0f} mm)", k_alps, (("alps", (2.5, 5.0), "white"),)),
              ("C", f"Control slice (z = {z_mm(k_ctrl):+.0f} mm)", k_ctrl, (("ctrl", (2.5,), "#56B4E9"),)))
    for ax, (letter, title, k, sets) in zip(axes[:2], panels):
        ax.imshow(np.transpose(colour_fa(v1[:, :, k, :], fa[:, :, k]), (1, 0, 2)), origin="lower", interpolation="bilinear")
        for setname, radii, colour in sets:
            circles(ax, setname, radii, colour, "axial")
        ax.set_xlim(24, 158)
        ax.set_ylim(44, 186)
        ax.set_title(title, fontsize=8, pad=3)
        ax.set_aspect("equal")
        ax.text(27, 47, "R", color="white", fontsize=8)
        ax.text(150, 47, "L", color="white", fontsize=8)
        ax.text(0.0, 1.035, case(letter), transform=ax.transAxes, fontsize=10, fontweight="bold", ha="left", va="bottom")
        ax.axis("off")
    p, a = CENTRES["alps"]["R_proj"], CENTRES["alps"]["R_assoc"]
    axes[0].annotate("projection", xy=(p[0], p[1] + 5.5), xytext=(p[0] + 4, p[1] + 26), color="white", fontsize=6.5,
                     ha="center", arrowprops=dict(arrowstyle="-", color="white", lw=0.5))
    axes[0].annotate("association", xy=(a[0], a[1] - 5.5), xytext=(a[0] - 2, a[1] - 26), color="white", fontsize=6.5,
                     ha="center", arrowprops=dict(arrowstyle="-", color="white", lw=0.5))
    ax = axes[2]
    ax.imshow(np.transpose(colour_fa(v1[:, j_cor, :, :], fa[:, j_cor, :]), (1, 0, 2)), origin="lower", interpolation="bilinear")
    circles(ax, "alps", (2.5,), "white", "coronal")
    circles(ax, "ctrl", (2.5,), "#56B4E9", "coronal")
    ax.set_aspect("equal")
    ax.set_xlim(24, 158)
    ax.set_ylim(30, 172)
    ax.set_title(f"Coronal view (y = {nib.affines.apply_affine(tpl.affine, (MIDLINE_I, j_cor, 0))[1]:+.0f} mm)", fontsize=8, pad=3)
    ax.text(27, 33, "R", color="white", fontsize=8)
    ax.text(150, 33, "L", color="white", fontsize=8)
    ax.text(0.0, 1.035, case("D"), transform=ax.transAxes, fontsize=10, fontweight="bold", ha="left", va="bottom")
    ax.axis("off")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "figures"))
    ap.add_argument("--allow-incomplete", action="store_true")
    ap.add_argument("--lowercase", action="store_true")
    ap.add_argument("--dpi", type=int, default=300)
    a = ap.parse_args()
    case = str.lower if a.lowercase else str
    flows = [flow(c, a.allow_incomplete) for c in COHORTS]

    plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig = plt.figure(figsize=(180 * MM, 188 * MM))
    ax = fig.add_axes([0.02, 0.385, 0.96, 0.605])
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.text(0.0, 1.0, case("A"), fontsize=10, fontweight="bold", ha="left", va="top")
    for f, x0 in zip(flows, (0.05, 0.55)):
        draw_flow(ax, f, x0)
    if any(f["incomplete"] for f in flows):
        fig.text(0.99, 0.998, "Processing not finished", ha="right", va="top", fontsize=7, color="#BC3C29")
    axes = [fig.add_axes([0.035 + 0.32 * k, 0.012, 0.30, 0.30 * 180 / 188 * 142 / 134]) for k in range(3)]
    for s in axes:
        s.set_facecolor("black")
    draw_slices(axes, case)
    os.makedirs(a.out, exist_ok=True)
    for ext, kw in (("png", dict(dpi=a.dpi)), ("pdf", {})):
        fig.savefig(os.path.join(a.out, f"figure1.{ext}"), facecolor="white", **kw)
    plt.close(fig)
    for f in flows:
        print(f["cohort"] + ": " + " -> ".join(f"{n}" for _, n, _ in f["boxes"])
              + (f" | not processed yet: {f['incomplete']}" if f["incomplete"] else ""))
        for label, n, excl in f["boxes"]:
            if excl:
                print(f"   after '{label}': " + "; ".join(f"{m} {t}" for t, m in excl))
    print("written:", os.path.join(a.out, "figure1.png"), "and .pdf")


if __name__ == "__main__":
    main()

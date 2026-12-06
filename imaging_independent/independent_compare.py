#!/usr/bin/env python3

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

DATA = Path(os.environ["DATA_ROOT"])


def icc_a1(x, y):
    Y = np.column_stack([x, y]).astype(float)
    n, k = Y.shape
    gm = Y.mean()
    ssr = k * ((Y.mean(1) - gm) ** 2).sum()
    ssc = n * ((Y.mean(0) - gm) ** 2).sum()
    sse = ((Y - gm) ** 2).sum() - ssr - ssc
    msr, msc, mse = ssr / (n - 1), ssc / (k - 1), sse / ((n - 1) * (k - 1))
    return (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n)


def schema(o, ind=0, maxlist=3):
    pad = "  " * ind
    if isinstance(o, dict):
        for k, v in o.items():
            if isinstance(v, (dict, list)):
                print(f"{pad}{k}: {type(v).__name__}")
                schema(v, ind + 1)
            else:
                print(f"{pad}{k}: {type(v).__name__}")
    elif isinstance(o, list):
        print(f"{pad}[{len(o)} items]")
        if o and isinstance(o[0], (dict, list)):
            schema(o[0], ind + 1)


def contra(side):
    return {"left": "right", "right": "left"}.get(side)


def ind_get(o):
    t = o["tumour"]
    side = t["side"]
    cs = contra(side)
    v = {"side": side,
         "core": t["volume_ml"]["core"], "oedema": t["volume_ml"]["oedema"],
         "primary": o["index"]["alps_r2.5_reoriented"]["contralateral"],
         "notreoriented": o["index"]["alps_r2.5_notreoriented"]["contralateral"],
         "r5": o["index"]["alps_r5_reoriented"]["contralateral"],
         "control": o["index"]["control_r2.5_reoriented"]["contralateral"]}
    sp = o["spheres"]
    v["valid_contra"] = (None if cs is None else
                         bool(sp[f"alps_r2.5_proj_{cs}"]["valid"] and sp[f"alps_r2.5_assoc_{cs}"]["valid"]))
    v["lateralised"] = t["lateralised"]
    v["contralateral_core"] = t["contralateral_core"]
    v["spheres"] = {k: (s["retained_fraction"], s["valid"]) for k, s in sp.items()}
    v["no_jacobian"] = {k: (s.get("n_voxels_jacobian_undefined"), s.get("n_retained_jacobian_undefined"))
                        for k, s in sp.items()}
    return v


SIDE_CODES = {"L": "left", "R": "right", "left": "left", "right": "right",
              "Left": "left", "Right": "right"}


def main_get(o):
    t = o["tumour"]
    if t.get("side") is not None and t["side"] not in SIDE_CODES:
        raise SystemExit(f"unexpected side code in main output: {t['side']!r}")
    side = SIDE_CODES.get(t.get("side"))
    cs = contra(side)
    c = {"left": "L", "right": "R"}.get(cs)
    idx, sp = o["index"], o["spheres"]
    v = {"side": side, "core": t.get("core_volume_ml"), "oedema": t.get("edema_volume_ml"),
         "lateralised": t.get("lateralised"), "contralateral_core": t.get("contralateral_core")}
    for key, name in (("primary", "alps_r2.5_{}_reoriented"),
                      ("notreoriented", "alps_r2.5_{}_notreoriented"),
                      ("r5", "alps_r5.0_{}_reoriented"),
                      ("control", "ctrl_r2.5_{}_reoriented")):
        v[key] = idx[name.format(c)] if c else None
    v["valid_contra"] = (None if c is None else
                         bool(sp[f"alps_r2.5_{c}_proj"]["valid"] and sp[f"alps_r2.5_{c}_assoc"]["valid"]))
    v["spheres"] = {}
    for k, s in sp.items():
        kind, r, hs, tract = k.split("_")
        r = r.replace("r5.0", "r5")
        kind = "control" if kind == "ctrl" else kind
        v["spheres"][f"{kind}_{r}_{tract}_{SIDE_CODES[hs]}"] = (s["retained_fraction"], s["valid"])
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["UCSF-PDGM", "UPENN-GBM"])
    ap.add_argument("--schema", action="store_true")
    ap.add_argument("--per-patient", action="store_true",
                    help="list relative differences by anonymous patient number")
    ap.add_argument("--detail", type=int, help="per-sphere ratios for patient k (diagnostic)")
    a = ap.parse_args()
    d = DATA / a.cohort
    pids = sorted(p.stem for p in (d / "independent").glob("*.json")
                  if (d / "derivatives" / p.stem / "measures.json").exists())
    if not pids:
        sys.exit("no patient with both outputs")
    if a.schema:
        schema(json.loads((d / "derivatives" / pids[0] / "measures.json").read_text()))
        return

    if a.detail:
        p = pids[a.detail - 1]
        oi = json.loads((d / "independent" / f"{p}.json").read_text())
        om = json.loads((d / "derivatives" / p / "measures.json").read_text())
        for k, sm in om["spheres"].items():
            kind, r, hs, tract = k.split("_")
            ki = (f"{'control' if kind == 'ctrl' else kind}_{r.replace('r5.0', 'r5')}_"
                  f"{tract}_{SIDE_CODES[hs]}")
            si = oi["spheres"][ki]
            line = (f"{ki:24s} retained {si['n_retained']:3d}/{sm['n_retained']:3d} "
                    f"valid {si['valid']!s:5s}/{sm['valid']!s:5s} axis "
                    f"{si.get('principal_component_expected_axis') or 0:.4f}/"
                    f"{sm.get('axis_component') or 0:.4f}")
            if si.get("reoriented") and sm.get("reoriented"):
                for fr in ("reoriented", "notreoriented"):
                    rat = [si[fr][e] / sm[fr][e] for e in ("Dxx", "Dyy", "Dzz")]
                    line += f" | {fr[:5]} " + " ".join(f"{x:.4f}" for x in rat)
                line += f" | FA {si['FA_mean'] / sm['mean_FA']:.4f} MD {si['MD_mean'] / sm['mean_MD']:.4f}"
            print(line)
        return

    rows = []
    for p in pids:
        I = ind_get(json.loads((d / "independent" / f"{p}.json").read_text()))
        M = main_get(json.loads((d / "derivatives" / p / "measures.json").read_text()))
        rows.append((I, M))
    n = len(rows)
    print(f"{a.cohort}: {n} patients with both implementations")

    fails = []
    res = {}
    for key, label in (("primary", "contralateral ALPS, 2.5 mm, reoriented [PRIMARY]"),
                       ("notreoriented", "contralateral ALPS, 2.5 mm, not reoriented"),
                       ("r5", "contralateral ALPS, 5 mm, reoriented"),
                       ("control", "contralateral control, 2.5 mm, reoriented")):
        pairs = [(i, I[key], M[key]) for i, (I, M) in enumerate(rows, 1)
                 if I[key] is not None and M[key] is not None]
        if len(pairs) < 3:
            print(f"  ICC(A,1) {label}: n = {len(pairs)}, not computed")
            res[key] = None
            continue
        x = np.array([q[1] for q in pairs])
        y = np.array([q[2] for q in pairs])
        icc = icc_a1(x, y)
        rel = np.abs(x - y) / np.abs(y)
        j = int(np.argmax(rel))
        res[key] = icc
        if a.per_patient:
            print("   ", label, "relative difference by patient:",
                  ", ".join(f"{q[0]}:{r:.2%}" for q, r in zip(pairs, rel)))
        print(f"  ICC(A,1) {label}: {icc:.4f} (n = {len(pairs)}); mean difference "
              f"indep - main {np.mean(x - y):+.4f}; largest relative difference "
              f"{rel[j]:.2%} (patient {pairs[j][0]})")
    if res["primary"] is None or res["primary"] < 0.99:
        fails.append("ICC of the primary exposure < 0.99")

    same_valid = [I["valid_contra"] == M["valid_contra"] for I, M in rows]
    share = np.mean(same_valid)
    diff_valid = [i for i, s in enumerate(same_valid, 1) if not s]
    print(f"  identical validity of the contralateral 2.5 mm index: {sum(same_valid)}/{n} "
          f"({share:.1%})" + (f"; differing: patients {diff_valid}" if diff_valid else ""))
    for i in diff_valid:
        I, M = rows[i - 1]
        print(f"    patient {i}: independent valid={I['valid_contra']}, main valid={M['valid_contra']}")
    if share < 0.95:
        fails.append("validity identical in < 95%")

    same_side = [I["side"] == M["side"] for I, M in rows]
    print(f"  tumour side identical in all: {all(same_side)} ({sum(same_side)}/{n})")
    if not all(same_side):
        fails.append("tumour side differs")

    for key in ("lateralised", "contralateral_core"):
        same = sum(I[key] == M[key] for I, M in rows)
        print(f"  identical {key} flag: {same}/{n}")
        if same != n:
            fails.append(f"{key} differs")
    nsph = agree = 0
    worst = (0.0, None, None)
    for i, (I, M) in enumerate(rows, 1):
        for k, (fi, vi) in I["spheres"].items():
            if k in M["spheres"]:
                fm, vm = M["spheres"][k]
                nsph += 1
                agree += vi == vm
                if vi != vm:
                    print(f"    sphere validity differs: patient {i}, {k}: independent {vi} "
                          f"(retained {fi:.3f}), main {vm} (retained {fm:.3f})")
                if abs(fi - fm) > worst[0]:
                    worst = (abs(fi - fm), i, k)
    print(f"  per-sphere validity identical: {agree}/{nsph}; largest retained-fraction "
          f"difference {worst[0]:.3f} (patient {worst[1]}, {worst[2]})")

    nj = [(i, k, c) for i, (I, M) in enumerate(rows, 1) for k, c in I["no_jacobian"].items()]
    before = sum(1 for i, k, c in nj if c[0] is None or c[1] is None)
    unchecked = [(i, k) for i, k, c in nj if c[1]]
    print(f"  spheres with voxels without a Jacobian (beyond the native field of view, or determinant "
          f"not positive): {sum(1 for i, k, c in nj if c[0])}/{len(nj)}; with a retained voxel among them "
          f"(reoriented measure not checked): {len(unchecked)}")
    for i, k in unchecked:
        print(f"    patient {i}, {k}")
    if before:
        fails.append(f"{before} spheres come from an independent output without the field-of-view counts: "
                     "run independent_measure.py again")
    if unchecked:
        fails.append("retained voxels without a Jacobian: reoriented measure of those spheres not checked")

    for key in ("core", "oedema"):
        dv = [abs(I[key] - M[key]) for I, M in rows if I[key] is not None and M[key] is not None]
        mx = max(dv) if dv else float("nan")
        print(f"  largest absolute difference in {key} volume: {mx:.4f} mL (n = {len(dv)})")
        if not dv or len(dv) < n or mx > 0.01:
            fails.append(f"{key} volume differs by more than 0.01 mL or is missing")

    print("RESULT:", "PASS" if not fails else "FAIL")
    for f in fails:
        print("  -", f)
    sys.exit(0 if not fails else 1)


if __name__ == "__main__":
    main()

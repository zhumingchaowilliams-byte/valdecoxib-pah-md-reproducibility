#!/usr/bin/env python3
"""
Step 1 for MD Figure Redesign (Fig 5 & Fig 6):
Compute full-resolution 30,003-frame 2D Free-Energy Landscapes (FEL, dG = -kBT ln(P/Pmax) at 310 K)
and rolling-mean smoothed trajectory caches (2.5 ns window on full 0.01 ns resolution).
"""
import os
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

BASE  = r"E:\A案_低氧肺血管_方法数据包_20261225"
CACHE = os.path.join(BASE, "figures_JAR_v3", "data_cache")
os.makedirs(CACHE, exist_ok=True)

XVG_B1 = os.path.join(BASE, "04_MD轨迹分析输出", "xvg", "A案_MD_batch1")
XVG_B2 = os.path.join(BASE, "04_MD轨迹分析输出", "xvg", "A案_MD_batch2")

KBT_310 = 0.0019872041 * 310.0  # kcal/mol = 0.61603


def load_xvg(path):
    rows = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s[0] in ("#", "@"):
                continue
            rows.append([float(x) for x in s.split()])
    arr = np.asarray(rows, dtype=float)
    if arr[-1, 0] > 500.0:
        arr[:, 0] /= 1000.0
    return arr


def rolling_mean(y, win_frames):
    return pd.Series(y).rolling(window=win_frames, center=True, min_periods=1).mean().to_numpy()


def sample_idx(n, step=20):
    idx = np.arange(0, n, step)
    if idx[-1] != n - 1:
        idx = np.append(idx, n - 1)
    return idx


# ---------------------------------------------------------------------
# 1. FULL 30,003-FRAME CA TRAJECTORIES -> FEL + SMOOTHED CURVES
# ---------------------------------------------------------------------
print("=== 1. Computing 2D FEL & rolling-mean CA trajectories ===")
ca_specs = [
    ("Val-CA12", os.path.join(XVG_B1, "val_ca12"), "lig2.xvg"),
    ("Val-CA2",  os.path.join(XVG_B1, "val_ca2"),  "lig3.xvg"),  # Zn excluded!
    ("Val-CA4",  os.path.join(XVG_B2, "val_ca4"),  "lig2.xvg"),
]

fel_rows = []
min_rows = []
smooth_rows = []

for sys_label, root_dir, lig_file in ca_specs:
    all_bb = []
    all_lig = []
    for rep in ("r1", "r2", "r3"):
        ana = os.path.join(root_dir, rep, "ana")
        bb = load_xvg(os.path.join(ana, "bb2.xvg"))
        core_path = os.path.join(ana, "core.xvg") if (sys_label == "Val-CA12" and rep == "r3") else os.path.join(ana, "core2.xvg")
        core = load_xvg(core_path)
        lig = load_xvg(os.path.join(ana, lig_file))

        t = bb[:, 0]
        bb_A = bb[:, 1] * 10.0
        core_A = core[:, 1] * 10.0
        lig_A = lig[:, 1] * 10.0

        # Skip frame 0 (0.000 ns) from FEL density? Keep all 10001 frames (negligible 0.01%)
        all_bb.append(bb_A)
        all_lig.append(lig_A)

        # Rolling window = 2.5 ns -> 251 frames at 0.01 ns step
        bb_sm = rolling_mean(bb_A, 251)
        core_sm = rolling_mean(core_A, 251)
        lig_sm = rolling_mean(lig_A, 251)

        idx = sample_idx(len(t), 20)  # 0.2 ns spacing (501 pts)
        for i in idx:
            smooth_rows.append((sys_label, rep, t[i], bb_A[i], bb_sm[i], core_A[i], core_sm[i], lig_A[i], lig_sm[i]))

    bb_cat = np.concatenate(all_bb)
    lig_cat = np.concatenate(all_lig)

    # Shared clean physical coordinate box across all 3 CA complexes
    xbins = np.linspace(0.6, 3.25, 65)
    ybins = np.linspace(0.0, 10.2, 65)
    H, xedges, yedges = np.histogram2d(bb_cat, lig_cat, bins=[xbins, ybins])
    Hs = gaussian_filter(H, sigma=1.15)
    pmax = Hs.max()

    xc = 0.5 * (xedges[:-1] + xedges[1:])
    yc = 0.5 * (yedges[:-1] + yedges[1:])

    # Threshold at 1e-3 of peak density so unpopulated regions stay crisp white
    thresh = pmax * 1e-3
    dG_mat = np.full_like(Hs, np.nan, dtype=float)
    mask = Hs >= thresh
    dG_mat[mask] = -KBT_310 * np.log(Hs[mask] / pmax)
    dG_mat[dG_mat > 4.5] = 4.5

    # Find exact global minimum
    mi, mj = np.unravel_index(np.nanargmax(Hs), Hs.shape)
    min_bb, min_lig = float(xc[mi]), float(yc[mj])
    min_rows.append((sys_label, min_bb, min_lig, len(bb_cat)))
    print(f"  {sys_label:8s}: n={len(bb_cat)} frames | global min (Cα={min_bb:.2f} Å, Lig={min_lig:.2f} Å) | lig mean={lig_cat.mean():.2f} Å")

    for i in range(len(xc)):
        for j in range(len(yc)):
            val = dG_mat[i, j]
            if not np.isnan(val):
                fel_rows.append((sys_label, xc[i], yc[j], val))

pd.DataFrame(fel_rows, columns=["system", "bb_A", "lig_A", "dG_kcal"]).to_csv(
    os.path.join(CACHE, "md_ca_fel.tsv"), sep="\t", index=False
)
pd.DataFrame(min_rows, columns=["system", "min_bb_A", "min_lig_A", "n_frames"]).to_csv(
    os.path.join(CACHE, "md_ca_fel_minima.tsv"), sep="\t", index=False
)
pd.DataFrame(smooth_rows, columns=[
    "system", "rep", "time_ns", "bb_raw", "bb_smooth", "core_raw", "core_smooth", "lig_raw", "lig_smooth"
]).to_csv(os.path.join(CACHE, "md_ca_smooth.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------------
# 2. SMOOTHED ETO CONTROLS (2.0 ns window)
# ---------------------------------------------------------------------
print("\n=== 2. Computing smoothed Eto-CA12 controls ===")
eto_sm_rows = []
for sys_label, sub_dir, reps, win, step in [
    ("Eto-CA12_wall",   os.path.join(XVG_B1, "eto_ca12_wall"),   ("r1", "r2", "r3"), 201, 20),
    ("Eto-CA12_nowall", os.path.join(XVG_B1, "eto_ca12_nowall"), ("r1",),             51,  5),
]:
    for rep in reps:
        ana = os.path.join(sub_dir, rep, "ana")
        dist5 = load_xvg(os.path.join(ana, "dist5.xvg"))
        znw = load_xvg(os.path.join(ana, "zn_water.xvg"))
        t = dist5[:, 0]
        o1 = dist5[:, 4] * 10.0
        o1_sm = rolling_mean(o1, win)
        w_A = znw[:, 1] * 10.0
        idx = sample_idx(len(t), step)
        for i in idx:
            eto_sm_rows.append((sys_label, rep, t[i], o1[i], o1_sm[i], w_A[i]))
        print(f"  {sys_label:15s} {rep}: Zn-O1={o1.mean():.3f}±{o1.std():.3f} Å | Zn-Wat={w_A.mean():.3f}±{w_A.std():.3f} Å")

pd.DataFrame(eto_sm_rows, columns=[
    "system", "rep", "time_ns", "zn_o1_raw", "zn_o1_smooth", "zn_wat_raw"
]).to_csv(os.path.join(CACHE, "md_eto_smooth.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------------
# 3. SMOOTHED VAL-PTGS2 TRAJECTORIES (2.5 ns window)
# ---------------------------------------------------------------------
print("\n=== 3. Computing smoothed Val-PTGS2 trajectories ===")
ptg_sm_rows = []
for rep in ("r1", "r2", "r3"):
    ana = os.path.join(XVG_B2, "val_ptgs2", rep, "ana")
    bb = load_xvg(os.path.join(ana, "bb2.xvg"))
    lig = load_xvg(os.path.join(ana, "lig2.xvg"))
    t = bb[:, 0]
    bb_A = bb[:, 1] * 10.0
    lig_A = lig[:, 1] * 10.0
    bb_sm = rolling_mean(bb_A, 251)
    lig_sm = rolling_mean(lig_A, 251)
    idx = sample_idx(len(t), 20)
    for i in idx:
        ptg_sm_rows.append((rep, t[i], bb_A[i], bb_sm[i], lig_A[i], lig_sm[i]))
    print(f"  Val-PTGS2 {rep}: Cα={bb_A.mean():.3f} Å | Lig={lig_A.mean():.3f}±{lig_A.std():.3f} Å")

pd.DataFrame(ptg_sm_rows, columns=[
    "rep", "time_ns", "bb_raw", "bb_smooth", "lig_raw", "lig_smooth"
]).to_csv(os.path.join(CACHE, "md_ptgs2_smooth.tsv"), sep="\t", index=False)

print("\n=== 02_prep_md_fel.py COMPLETE ===")

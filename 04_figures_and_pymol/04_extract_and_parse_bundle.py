#!/usr/bin/env python3
"""
Extract A案_MD与3D出图补齐包.tar.gz, copy & smart-trim all 9 PyMOL 3.1.0 PNGs,
and parse:
  1) pilot_2aw1 nonbonded_cord.xvg & cord.xvg -> data_cache/pilot_2aw1_traces.tsv
  2) 15x rmsf.xvg -> data_cache/md_extra_rmsf.tsv
  3) 15x rg.xvg, sasa.xvg, hbond_num.xvg -> data_cache/md_extra_rg_sasa_hb.tsv & md_extra_hbond_summary.tsv
  4) ptgs2_r1/r2/r3_DECOMP.dat -> data_cache/ptgs2_decomp_gb.tsv & ptgs2_decomp_pb.tsv
"""
import os
import re
import shutil
import tarfile
import numpy as np
import pandas as pd
from PIL import Image, ImageChops

TAR_PATH = r"C:\Users\14907\.gemini\antigravity\brain\242d3216-6be1-4094-9d62-87a1ecc307ac\.user_uploaded\media_1798171927628_5b6a97d6.gz"
BASE     = r"E:\A案_低氧肺血管_方法数据包_20261225"
EXT_ROOT = os.path.join(BASE, "04_MD轨迹分析输出", "postproc_20261225")
OUT      = os.path.join(BASE, "figures_JAR_v3")
CACHE    = os.path.join(OUT, "data_cache")
PYMOL_D  = os.path.join(OUT, "pymol_renders")
for d in (EXT_ROOT, CACHE, PYMOL_D):
    os.makedirs(d, exist_ok=True)

# ---------------------------------------------------------------------
# 1. EXTRACT ARCHIVE
# ---------------------------------------------------------------------
print("=== 1. Extracting server bundle ===")
with tarfile.open(TAR_PATH, "r:gz") as tf:
    tf.extractall(EXT_ROOT)
PKG = os.path.join(EXT_ROOT, "A案_MD与3D出图补齐包")
assert os.path.isdir(PKG), f"Expected {PKG}"
print(f"  Extracted to {PKG}")

# ---------------------------------------------------------------------
# 2. COPY & SMART-TRIM 9 PYMOL PNGs (keep ~3% clean white margin)
# ---------------------------------------------------------------------
print("\n=== 2. Copying & trimming 9 PyMOL PNGs ===")
py_src = os.path.join(PKG, "pymol_renders")
for fn in sorted(os.listdir(py_src)):
    if not fn.endswith(".png"):
        continue
    sp = os.path.join(py_src, fn)
    dp = os.path.join(PYMOL_D, fn)
    shutil.copy2(sp, dp)

    im = Image.open(dp).convert("RGB")
    bg = Image.new("RGB", im.size, (255, 255, 255))
    diff = ImageChops.difference(im, bg)
    # Slight threshold so off-white JPEG/antialias pixels don't block trimming
    bbox = diff.point(lambda p: 255 if p > 8 else 0).getbbox()
    if bbox:
        bw = bbox[2] - bbox[0]
        bh = bbox[3] - bbox[1]
        pad = int(0.035 * max(bw, bh))
        x0 = max(0, bbox[0] - pad)
        y0 = max(0, bbox[1] - pad)
        x1 = min(im.width, bbox[2] + pad)
        y1 = min(im.height, bbox[3] + pad)
        trimmed = im.crop((x0, y0, x1, y1))
    else:
        trimmed = im
    tp = os.path.join(PYMOL_D, fn.replace(".png", "_trim.png"))
    trimmed.save(tp, dpi=(600, 600))
    print(f"  {fn:36s} {im.size} -> trim {trimmed.size}")

# ---------------------------------------------------------------------
# HELPER: LOAD XVG
# ---------------------------------------------------------------------
def load_xvg(path):
    rows = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s[0] in ("#", "@"):
                continue
            rows.append([float(x) for x in s.split()])
    return np.asarray(rows, dtype=float)


def rolling_mean(y, win):
    return pd.Series(y).rolling(window=win, center=True, min_periods=1).mean().to_numpy()


def sample_idx(n, step=20):
    idx = np.arange(0, n, step)
    if idx[-1] != n - 1:
        idx = np.append(idx, n - 1)
    return idx


# ---------------------------------------------------------------------
# 3. PARSE 2AW1 10 ns PILOT TRACES
# ---------------------------------------------------------------------
print("\n=== 3. Parsing 2AW1 10 ns pilot traces ===")
pil_dir = os.path.join(PKG, "pilot_2aw1")
nb = load_xvg(os.path.join(pil_dir, "nonbonded_cord.xvg"))
bd = load_xvg(os.path.join(pil_dir, "cord.xvg"))
# Verify units (ps -> ns)
nb_t = nb[:, 0] / 1000.0 if nb[-1, 0] > 50 else nb[:, 0]
bd_t = bd[:, 0] / 1000.0 if bd[-1, 0] > 50 else bd[:, 0]
bond_cols = ["His94 NE2", "His96 NE2", "His119 ND1", "Val N1"]

pilot_rows = []
for i in range(len(nb)):
    for j, bn in enumerate(bond_cols):
        pilot_rows.append(("Non-bonded (0–0.85 ns)", nb_t[i], bn, nb[i, j + 1] * 10.0))

bd_idx = sample_idx(len(bd), 4)  # every 20 ps -> ~501 pts
for i in bd_idx:
    for j, bn in enumerate(bond_cols):
        pilot_rows.append(("Bonded-Zn (0–10 ns)", bd_t[i], bn, bd[i, j + 1] * 10.0))

pd.DataFrame(pilot_rows, columns=["model", "time_ns", "bond", "dist_A"]).to_csv(
    os.path.join(CACHE, "pilot_2aw1_traces.tsv"), sep="\t", index=False
)
print(f"  nonbonded: {len(nb)} frames (0..{nb_t[-1]:.3f} ns), means={[round(nb[:,j+1].mean()*10,3) for j in range(4)]}")
print(f"  bonded   : {len(bd)} frames (0..{bd_t[-1]:.3f} ns), means={[round(bd[:,j+1].mean()*10,3) for j in range(4)]}")

# ---------------------------------------------------------------------
# 4. PARSE 60 MD EXTRA XVGs (RMSF, Rg, SASA, H-bond)
# ---------------------------------------------------------------------
print("\n=== 4. Parsing 60 md_extra XVGs ===")
ext_md = os.path.join(PKG, "md_extra")
sys_map = [
    ("val_ca12",      "Val-CA12"),
    ("val_ca2",       "Val-CA2"),
    ("val_ca4",       "Val-CA4"),
    ("eto_ca12_wall", "Eto-CA12 wall"),
    ("val_ptgs2",     "Val-PTGS2"),
]

rmsf_rows = []
ts_rows   = []
hb_sum_rows = []
hb_freq_rows = []

for dir_name, label in sys_map:
    all_hb = []
    all_rg = []
    all_sasa = []
    for rep in ("r1", "r2", "r3"):
        rd = os.path.join(ext_md, dir_name, rep)
        rmsf = load_xvg(os.path.join(rd, "rmsf.xvg"))
        for r_i, val_nm in rmsf:
            rmsf_rows.append((label, rep, int(round(r_i)), val_nm * 10.0))

        rg = load_xvg(os.path.join(rd, "rg.xvg"))
        sasa = load_xvg(os.path.join(rd, "sasa.xvg"))
        hb = load_xvg(os.path.join(rd, "hbond_num.xvg"))

        t_rg = rg[:, 0] / 1000.0 if rg[-1, 0] > 500 else rg[:, 0]
        t_sa = sasa[:, 0] / 1000.0 if sasa[-1, 0] > 500 else sasa[:, 0]
        t_hb = hb[:, 0] / 1000.0 if hb[-1, 0] > 500 else hb[:, 0]

        rg_A = rg[:, 1] * 10.0
        sasa_nm2 = sasa[:, 1]
        hb_n = hb[:, 1]

        all_rg.append(rg_A)
        all_sasa.append(sasa_nm2)
        all_hb.append(hb_n)

        # Downsample cleanly to ~501 pts (0.2 ns spacing) after 2.5 ns rolling mean
        step_rg = max(1, len(t_rg) // 500)
        step_sa = max(1, len(t_sa) // 500)
        step_hb = max(1, len(t_hb) // 500)
        rg_sm = rolling_mean(rg_A, max(1, int(2.5 / max(1e-6, t_rg[1] - t_rg[0]))))
        sa_sm = rolling_mean(sasa_nm2, max(1, int(2.5 / max(1e-6, t_sa[1] - t_sa[0]))))
        hb_sm = rolling_mean(hb_n, max(1, int(2.5 / max(1e-6, t_hb[1] - t_hb[0]))))

        # Align on common sampled length (each usually 10001 frames)
        if len(t_rg) == len(t_sa) == len(t_hb):
            idx = sample_idx(len(t_rg), 20)
            for i in idx:
                ts_rows.append((label, rep, t_rg[i], rg_A[i], rg_sm[i], sasa_nm2[i], sa_sm[i], hb_n[i], hb_sm[i]))
        else:
            # Handle differing frame counts gracefully via interpolation onto 0..100 ns grid
            grid = np.linspace(0, 100, 501)
            for g, rv, rvs, sv, svs, hv, hvs in zip(
                grid,
                np.interp(grid, t_rg, rg_A), np.interp(grid, t_rg, rg_sm),
                np.interp(grid, t_sa, sasa_nm2), np.interp(grid, t_sa, sa_sm),
                np.interp(grid, t_hb, hb_n), np.interp(grid, t_hb, hb_sm),
            ):
                ts_rows.append((label, rep, g, rv, rvs, sv, svs, hv, hvs))

    rg_cat = np.concatenate(all_rg)
    sa_cat = np.concatenate(all_sasa)
    hb_cat = np.concatenate(all_hb)
    hb_int = np.rint(hb_cat).astype(int)
    print(f"  {label:14s}: Rg={rg_cat.mean():.2f}±{rg_cat.std():.2f} Å | SASA={sa_cat.mean():.1f}±{sa_cat.std():.1f} nm² | HB={hb_cat.mean():.2f}±{hb_cat.std():.2f} (>=1: {(hb_int>=1).mean()*100:.1f}%)")

    hb_sum_rows.append((label, rg_cat.mean(), rg_cat.std(), sa_cat.mean(), sa_cat.std(), hb_cat.mean(), hb_cat.std(), (hb_int >= 1).mean() * 100.0))
    for bin_lbl, mask in [
        ("0", hb_int == 0),
        ("1", hb_int == 1),
        ("2", hb_int == 2),
        ("≥3", hb_int >= 3),
    ]:
        hb_freq_rows.append((label, bin_lbl, mask.mean() * 100.0))

pd.DataFrame(rmsf_rows, columns=["system", "rep", "resid", "rmsf_A"]).to_csv(
    os.path.join(CACHE, "md_extra_rmsf.tsv"), sep="\t", index=False
)
pd.DataFrame(ts_rows, columns=["system", "rep", "time_ns", "rg_A", "rg_smooth", "sasa_nm2", "sasa_smooth", "hb_n", "hb_smooth"]).to_csv(
    os.path.join(CACHE, "md_extra_rg_sasa_hb.tsv"), sep="\t", index=False
)
pd.DataFrame(hb_sum_rows, columns=["system", "rg_mean", "rg_sd", "sasa_mean", "sasa_sd", "hb_mean", "hb_sd", "hb_ge1_pct"]).to_csv(
    os.path.join(CACHE, "md_extra_summary.tsv"), sep="\t", index=False
)
pd.DataFrame(hb_freq_rows, columns=["system", "hb_bin", "pct"]).to_csv(
    os.path.join(CACHE, "md_extra_hbond_freq.tsv"), sep="\t", index=False
)

# ---------------------------------------------------------------------
# 5. PARSE VAL-PTGS2 PER-RESIDUE MM-PBSA DECOMPOSITION (.dat DELTAS)
# ---------------------------------------------------------------------
print("\n=== 5. Parsing Val-PTGS2 DECOMP.dat (GB & PB DELTAS) ===")


def parse_decomp_dat(dat_path):
    with open(dat_path, "r", encoding="utf-8", errors="ignore") as f:
        lines = [l.rstrip() for l in f]
    mode = None
    in_deltas = False
    out = {"GB": [], "PB": []}
    for l in lines:
        s = l.strip()
        if "Generalized Born" in s and "Decomposition" in s:
            mode = "GB"
            in_deltas = False
            continue
        if "Poisson Boltzmann" in s and "Decomposition" in s:
            mode = "PB"
            in_deltas = False
            continue
        if s.startswith("DELTAS:"):
            in_deltas = True
            continue
        if in_deltas and mode in ("GB", "PB"):
            if s.startswith("R:A:"):
                parts = [p.strip() for p in s.split(",")]
                res_raw = parts[0]  # R:A:HIS:57
                toks = res_raw.split(":")
                res_lbl = f"{toks[2].capitalize()}{toks[3]}"
                res_num = int(toks[3])
                # Cols: Res, Int(3), VDW(3), EEL(3), Polar(3), Nonpol(3), Total(3)
                # Indices for Avg: 1, 4, 7, 10, 13, 16
                out[mode].append({
                    "residue": res_lbl,
                    "resnum": res_num,
                    "internal": float(parts[1]),
                    "vdw": float(parts[4]),
                    "eel": float(parts[7]),
                    "polar": float(parts[10]),
                    "nonpolar": float(parts[13]),
                    "total": float(parts[16]),
                })
            elif s == "" and len(out[mode]) > 0:
                in_deltas = False
    return out


gb_all, pb_all = [], []
for rep in ("r1", "r2", "r3"):
    dp = os.path.join(PKG, "mmpbsa_decomp", f"ptgs2_{rep}", f"ptgs2_{rep}_DECOMP.dat")
    parsed = parse_decomp_dat(dp)
    for row in parsed["GB"]:
        row["rep"] = rep
        gb_all.append(row)
    for row in parsed["PB"]:
        row["rep"] = rep
        pb_all.append(row)
    print(f"  ptgs2_{rep}: parsed {len(parsed['GB'])} GB residues, {len(parsed['PB'])} PB residues")

df_gb = pd.DataFrame(gb_all)
df_pb = pd.DataFrame(pb_all)
df_gb.to_csv(os.path.join(CACHE, "ptgs2_decomp_gb.tsv"), sep="\t", index=False)
df_pb.to_csv(os.path.join(CACHE, "ptgs2_decomp_pb.tsv"), sep="\t", index=False)

top_gb = df_gb.groupby(["residue", "resnum"])[["vdw", "eel", "polar", "nonpolar", "total"]].mean().reset_index()
top_gb = top_gb.sort_values("total").head(15)
print("\n  Top 15 GB favorable residues (3-rep mean, kcal/mol):")
print(top_gb.to_string(index=False))

print("\n=== 04_extract_and_parse_bundle.py COMPLETE ===")

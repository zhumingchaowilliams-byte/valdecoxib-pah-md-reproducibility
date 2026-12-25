#!/usr/bin/env python3
"""
Copy uploaded GSE210248_umap_targets.tsv.gz to figures_JAR_v3/data_cache/
and compute exact Nebulosa-style expression-weighted 2D Gaussian KDE scores
for CA2, CA12, CA4, PTGS2, and PTGDS.
"""
import os
import shutil
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

SRC   = r"C:\Users\14907\.gemini\antigravity\brain\242d3216-6be1-4094-9d62-87a1ecc307ac\.user_uploaded\media_1798167922821_a6d9144f.gz"
BASE  = r"E:\A案_低氧肺血管_方法数据包_20261225"
CACHE = os.path.join(BASE, "figures_JAR_v3", "data_cache")
os.makedirs(CACHE, exist_ok=True)

DST = os.path.join(CACHE, "GSE210248_umap_targets.tsv.gz")
shutil.copy2(SRC, DST)
print(f"Copied to {DST} ({os.path.getsize(DST)/1024:.1f} KB)")

df = pd.read_csv(DST, sep="\t", compression="gzip")
assert df["UMAP_1"].isna().sum() == 0 and df["UMAP_2"].isna().sum() == 0, "NaN UMAP coords found!"
print(f"Loaded {len(df)} cells, {df['celltype'].nunique()} compartments")

x = df["UMAP_1"].to_numpy(dtype=float)
y = df["UMAP_2"].to_numpy(dtype=float)

# Clean padded 180x180 grid
pad_x = 0.04 * (x.max() - x.min())
pad_y = 0.04 * (y.max() - y.min())
xbins = np.linspace(x.min() - pad_x, x.max() + pad_x, 181)
ybins = np.linspace(y.min() - pad_y, y.max() + pad_y, 181)

# Map each cell to its grid index
xi = np.clip(np.searchsorted(xbins, x, side="right") - 1, 0, 179)
yi = np.clip(np.searchsorted(ybins, y, side="right") - 1, 0, 179)

# Slight background cell density for stability check
for gene in ["CA2", "CA12", "CA4", "PTGS2", "PTGDS"]:
    w = df[gene].to_numpy(dtype=float)
    H, _, _ = np.histogram2d(x, y, bins=[xbins, ybins], weights=w)
    Hs = gaussian_filter(H, sigma=2.8)
    # Evaluate smoothed expression density at each cell
    d_cell = Hs[xi, yi]
    # Normalize to [0, 1] using 99.5th percentile of positive density cells (prevents washout)
    pos = d_cell[d_cell > 0]
    scale = np.percentile(pos, 99.5) if len(pos) > 0 else 1.0
    if scale <= 0:
        scale = d_cell.max() if d_cell.max() > 0 else 1.0
    d_norm = np.clip(d_cell / scale, 0.0, 1.0)
    df[f"{gene}_kde"] = np.round(d_norm, 4)

    top_ct = df.groupby("celltype")[f"{gene}_kde"].mean().sort_values(ascending=False)
    print(f"  {gene:6s} top KDE compartment: {top_ct.index[0]} ({top_ct.iloc[0]:.3f}), 2nd: {top_ct.index[1]} ({top_ct.iloc[1]:.3f})")

out_kde = os.path.join(CACHE, "GSE210248_umap_kde.tsv.gz")
df.to_csv(out_kde, sep="\t", index=False, compression="gzip")
print(f"Saved enriched UMAP+KDE table: {out_kde} ({os.path.getsize(out_kde)/1024:.1f} KB)")

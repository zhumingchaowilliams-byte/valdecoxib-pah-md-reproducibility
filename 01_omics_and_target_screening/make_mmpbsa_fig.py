#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""图 17：Val–PTGS2 三条 100 ns 轨迹 50 至 100 ns 的 MM-PBSA ΔTOTAL 逐帧走势（GB 与 PB）。
输入：results/mmpbsa_ptgs2/mmpbsa_frames.tsv
输出：results/mmpbsa_ptgs2/fig17_val_ptgs2_mmpbsa.svg
"""
import csv, os

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(os.path.dirname(HERE), "results", "mmpbsa_ptgs2")
rows = list(csv.DictReader(open(os.path.join(BASE, "mmpbsa_frames.tsv")), delimiter="\t"))
SER = [(1, "#2f6fb0"), (2, "#d9822b"), (3, "#5a8f3d")]

W, H = 920, 430
PAD_L, PAD_R, PAD_TOP, PAD_BOT = 64, 20, 70, 52
GAP = 44
PW = (W - PAD_L - PAD_R - GAP) / 2
PH = H - PAD_TOP - PAD_BOT

def panel(x0, key, title, ymin, ymax, ticks):
    out = ['<text x="%.1f" y="%d" font-size="15" font-weight="bold" text-anchor="middle" fill="#1f2933">%s</text>'
           % (x0 + PW / 2, 34, title)]
    def py(v):
        return PAD_TOP + PH - (v - ymin) / (ymax - ymin) * PH
    def px(t):
        return x0 + (t - 50) / 50.0 * PW
    for tv in ticks:
        yy = py(tv)
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#e6e6e6"/>' % (x0, yy, x0 + PW, yy))
        out.append('<text x="%.1f" y="%.1f" font-size="12" text-anchor="end" fill="#52606d">%d</text>' % (x0 - 6, yy + 4, tv))
    for tx in (50, 60, 70, 80, 90, 100):
        xx = px(tx)
        out.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#b8b8b8"/>' % (xx, PAD_TOP + PH, xx, PAD_TOP + PH + 4))
        out.append('<text x="%.1f" y="%d" font-size="12" text-anchor="middle" fill="#52606d">%d</text>' % (xx, PAD_TOP + PH + 20, tx))
    out.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#8a8a8a"/>' % (x0, PAD_TOP + PH, x0 + PW, PAD_TOP + PH))
    out.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#8a8a8a"/>' % (x0, PAD_TOP, x0, PAD_TOP + PH))
    out.append('<text x="%.1f" y="%d" font-size="12" text-anchor="middle" fill="#52606d">时间 / ns</text>' % (x0 + PW / 2, H - 14))
    out.append('<text x="18" y="%.1f" font-size="12" text-anchor="middle" fill="#52606d" transform="rotate(-90 18 %.1f)">ΔTOTAL / kcal·mol⁻¹</text>' % (PAD_TOP + PH / 2, PAD_TOP + PH / 2))
    for rep, col in SER:
        pts = [(float(r["time_ns"]), float(r[key])) for r in rows if int(r["rep"]) == rep]
        p = " ".join("%.1f,%.1f" % (px(t), py(v)) for t, v in pts)
        out.append('<polyline fill="none" stroke="%s" stroke-width="1.5" points="%s"/>' % (col, p))
    return out

svg = ['<?xml version="1.0" encoding="UTF-8"?>',
       '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" font-family="Microsoft YaHei, SimHei, Arial, sans-serif">' % (W, H, W, H),
       '<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H),
       '<text x="%d" y="18" font-size="16" font-weight="bold" text-anchor="middle" fill="#1f2933">Val–PTGS2 三条 100 ns 轨迹的 MM-PBSA ΔTOTAL（50 至 100 ns，每 1 ns 一帧，不含熵）</text>' % (W // 2)]
svg += panel(PAD_L, "GB_dTOTAL", "A  GB（igb=5，saltcon 0.150 M）", -56, -28, [-54, -48, -42, -36, -30])
svg += panel(PAD_L + PW + GAP, "PB_dTOTAL", "B  PB（istrng 0.150 M，默认非极性模型）", -18, 14, [-16, -8, 0, 8])
# 图例
lx = PAD_L + 8
for i, (rep, col) in enumerate(SER):
    x = lx + i * 96
    y = 50
    svg.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="%s" stroke-width="2"/>' % (x, y, x + 22, y, col))
    svg.append('<text x="%d" y="%d" font-size="12" fill="#1f2933">r%d</text>' % (x + 28, y + 4, rep))
svg.append('</svg>')
os.makedirs(BASE, exist_ok=True)
with open(os.path.join(BASE, "fig17_val_ptgs2_mmpbsa.svg"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(svg))
print("written")

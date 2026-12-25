#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig_cord_svg.py —— Zn 配位距离轨迹图（手写 SVG，不依赖 matplotlib）

上panel 非键模型（解体），下 panel 键合模型（保持）。横轴时间 ps，纵轴 Zn–N 距离 Å，
1.8–2.4 Å 画成浅色窗口带，一眼能看出哪条线跑出窗口。

用法： python fig_cord_svg.py nonbonded.xvg bonded.xvg out.svg
"""
import math
import sys

W, H = 1600, 1010
MARGIN_L, MARGIN_R = 110, 230
PANEL_H = 300
X0, X1 = MARGIN_L, W - MARGIN_R
COLORS = ["#C0392B", "#1F6FB2", "#2E8B57", "#8E44AD"]
NAMES = ["His94 NE2", "His96 NE2", "His119 ND1", "配体磺酰胺 N1"]


def read_xvg(path):
    t, cols = [], []
    for line in open(path, encoding="utf-8", errors="replace"):
        s = line.strip()
        if not s or s[0] in "#@":
            continue
        v = [float(x) for x in s.split()]
        t.append(v[0])
        while len(cols) < len(v) - 1:
            cols.append([])
        for k in range(len(v) - 1):
            cols[k].append(v[k + 1] * 10.0)
    return t, cols


def nice_step(tmax):
    raw = tmax / 4.0
    mag = 10 ** int(math.floor(math.log10(raw)))
    for m in (1, 2, 2.5, 5, 10):
        if raw <= m * mag:
            return m * mag
    return 10 * mag


def panel(y0, title, t, cols, ymax, note):
    g = []
    g.append('<text x="%d" y="%d" font-size="30" font-weight="600" fill="#1a1a1a">%s</text>'
             % (X0, y0 - 26, title))
    g.append('<text x="%d" y="%d" font-size="21" fill="#555" text-anchor="end">%s</text>'
             % (X1, y0 - 26, note))
    # 窗口带 1.8-2.4
    def ypix(v):
        return y0 + PANEL_H - (v / ymax) * PANEL_H
    g.append('<rect x="%d" y="%.1f" width="%d" height="%.1f" fill="#2E8B57" opacity="0.12"/>'
             % (X0, ypix(2.4), X1 - X0, ypix(1.8) - ypix(2.4)))
    g.append('<text x="%d" y="%.1f" font-size="18" fill="#2E8B57" text-anchor="end">1.8–2.4 Å 判据窗口</text>'
             % (X1 - 12, ypix(2.4) - 8))
    # 坐标轴
    g.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#333" stroke-width="2"/>'
             % (X0, y0, X0, y0 + PANEL_H))
    g.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#333" stroke-width="2"/>'
             % (X0, y0 + PANEL_H, X1, y0 + PANEL_H))
    for v in range(0, int(ymax) + 1, 2):
        y = ypix(v)
        g.append('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#ddd" stroke-width="1"/>'
                 % (X0, y, X1, y))
        g.append('<text x="%d" y="%.1f" font-size="20" text-anchor="end" fill="#444">%d</text>'
                 % (X0 - 12, y + 7, v))
    g.append('<text x="30" y="%.1f" font-size="21" fill="#444" transform="rotate(-90 30 %.1f)">Zn–N 距离 (Å)</text>'
             % (y0 + PANEL_H / 2, y0 + PANEL_H / 2))
    tmax = max(t) if t else 1.0
    for k, c in enumerate(cols):
        pts = " ".join("%.1f,%.1f" % (X0 + (tt / tmax) * (X1 - X0), ypix(min(v, ymax)))
                       for tt, v in zip(t, c))
        g.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="2.2" '
                 'stroke-linejoin="round"/>' % (pts, COLORS[k % len(COLORS)]))
    step = nice_step(tmax)
    v = 0
    while v <= tmax + 1e-9:
        x = X0 + (v / tmax) * (X1 - X0)
        g.append('<text x="%.1f" y="%d" font-size="19" text-anchor="middle" fill="#444">%d</text>'
                 % (x, y0 + PANEL_H + 30, round(v)))
        v += step
    g.append('<text x="%.1f" y="%d" font-size="20" text-anchor="middle" fill="#444">时间 (ps)</text>'
             % ((X0 + X1) / 2, y0 + PANEL_H + 60))
    return g


def main():
    nb, bd, out = sys.argv[1], sys.argv[2], sys.argv[3]
    t1, c1 = read_xvg(nb)
    t2, c2 = read_xvg(bd)

    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d">'
           % (W, H, W, H),
           '<rect width="100%" height="100%" fill="#ffffff"/>',
           '<text x="%d" y="46" font-size="34" font-weight="700" fill="#111">'
           '图 X　amber99sb-ildn 默认非键 Zn 模型与键合配位模型的对比（2AW1，伐地考昔阴离子–CA2）</text>'
           % MARGIN_L]
    svg += panel(130, "A　非键模型：Zn–His₃ 在 0.4 ns 内解体",
                 t1, c1, 6, "残余轨迹 %.0f ps，人为终止" % max(t1))
    svg += panel(600, "B　键合模型：四条配位键全程保持",
                 t2, c2, 6, "%.1f ns" % (max(t2) / 1000.0))
    # 图例
    lx, ly = X1 + 26, 160
    for k, nm in enumerate(NAMES):
        svg.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="%s" stroke-width="4"/>'
                   % (lx, ly + k * 38, lx + 34, ly + k * 38, COLORS[k % len(COLORS)]))
        svg.append('<text x="%d" y="%d" font-size="21" fill="#222">%s</text>'
                   % (lx + 44, ly + k * 38 + 7, nm))
    svg.append('</svg>')
    open(out, "w", encoding="utf-8").write("\n".join(svg))
    print("写出 %s" % out)


if __name__ == "__main__":
    main()

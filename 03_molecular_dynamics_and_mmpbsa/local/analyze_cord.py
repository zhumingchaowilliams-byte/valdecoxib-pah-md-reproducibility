#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_cord.py —— 统计 Zn 配位距离分布

输入：gmx pairdist 产出的一维距离轨迹（第一列时间 ps，其后每列一个 Zn–N 距离，单位 nm）
      GROMACS 2026 的 pairdist 用 -refgrouping none -selgrouping none -o 输出补齐矩阵
可选：index.ndx，用 CORD 组的原子顺序给每列还原标签

判据（朱老师 2026-12-07 定）：Zn–N 落在 1.8–2.4 Å 记配位保持。
另报 <1.6 Å（塌缩）与 >3.0 Å（失去配位）的比例，区分两种失败模式。
"""
import sys
import statistics as st


def read_xvg(path):
    legend, data = [], []
    for line in open(path, encoding="utf-8", errors="replace"):
        s = line.strip()
        if not s or s[0] == "#":
            continue
        if s[0] == "@":
            if "legend" in s and '"' in s:
                legend.append(s.split('"')[1])
            continue
        data.append([float(v) for v in s.split()])
    # 第 1 列是时间（ps），保持原样；其余各列由 nm 换算为 Å
    for row in data:
        for k in range(1, len(row)):
            row[k] *= 10.0
    return legend, data


def cord_atoms(ndx):
    ids, on = [], False
    for line in open(ndx, encoding="utf-8", errors="replace"):
        s = line.strip()
        if s.startswith("["):
            on = s.replace(" ", "") == "[CORD]"
            continue
        if on and s and not s.startswith(";"):
            ids.extend(int(v) for v in s.split())
    return ids


def main():
    legend, data = read_xvg(sys.argv[1])
    if not data:
        sys.exit("xvg 无数据")
    ncol = len(data[0]) - 1
    labels = ["配对 %d" % (c + 1) for c in range(ncol)]
    if len(sys.argv) > 2:
        ids = cord_atoms(sys.argv[2])
        if len(ids) == ncol:
            labels = ["原子 %d" % i for i in ids]
        elif legend:
            labels[0] = legend[0]

    t = [r[0] for r in data]
    print("帧数 %d，时间 %.1f–%.1f ps，配对数 %d" % (len(data), t[0], t[-1], ncol))
    print()
    print("%-12s %7s %6s %7s %7s %8s %7s %7s"
          % ("配对", "均值", "标准差", "最小", "最大", "1.8-2.4", "<1.6", ">3.0"))
    rows = []
    for c in range(1, ncol + 1):
        v = [r[c] for r in data]
        ok = sum(1 for x in v if 1.8 <= x <= 2.4) / len(v)
        lo = sum(1 for x in v if x < 1.6) / len(v)
        hi = sum(1 for x in v if x > 3.0) / len(v)
        rows.append((labels[c - 1], st.mean(v), st.pstdev(v), min(v), max(v), ok, lo, hi))
        print("%-12s %7.2f %6.2f %7.2f %7.2f %7.1f%% %6.1f%% %6.1f%%"
              % (labels[c - 1], st.mean(v), st.pstdev(v), min(v), max(v),
                 100 * ok, 100 * lo, 100 * hi))

    print()
    print("分段均值（首 10% 与末 10% 区间，Å）：")
    for c in range(1, ncol + 1):
        v = [r[c] for r in data]
        h = max(1, len(v) // 10)
        print("  %-12s %6.2f / %6.2f" % (labels[c - 1], st.mean(v[:h]), st.mean(v[-h:])))

    with open("cord_summary.tsv", "w", encoding="utf-8") as fh:
        fh.write("pair\tmean_A\tsd_A\tmin_A\tmax_A\tfrac_1.8_2.4\tfrac_lt1.6\tfrac_gt3.0\n")
        for r in rows:
            fh.write("%s\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\n" % r)
    print("\n写出 cord_summary.tsv")


if __name__ == "__main__":
    main()

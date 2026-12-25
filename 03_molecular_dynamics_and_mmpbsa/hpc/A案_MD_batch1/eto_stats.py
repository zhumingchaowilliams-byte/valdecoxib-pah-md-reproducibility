#!/usr/bin/env python3
# eto_stats.py <dist5.xvg> <bb.xvg> <lig.xvg>
import sys

def rd(fn):
    xs, ys = [], []
    for l in open(fn):
        if l[0] in "@#":
            continue
        p = l.split()
        if len(p) < 2:
            continue
        xs.append(float(p[0]))
        ys.append([float(v) for v in p[1:]])
    return xs, ys

dx, dy = rd(sys.argv[1])
names = ["His1(1379 NE2)", "His2(1415 NE2)", "His3(1751 ND1)", "O1", "O2"]
print("== Zn 距离（A） n=%d 帧，0-%.1f ns" % (len(dy), dx[-1]))
for i, nm in enumerate(names):
    v = [r[i] * 10 for r in dy]
    inwin = 100.0 * sum(1 for x in v if 1.8 <= x <= 2.4) / len(v)
    mean = sum(v) / len(v)
    sd = (sum((x - mean) ** 2 for x in v) / len(v)) ** 0.5
    print("  %-16s 均值 %.3f  SD %.3f  范围 %.2f-%.2f  1.8-2.4A占比 %.1f%%"
          % (nm, mean, sd, min(v), max(v), inwin))

bx, by = rd(sys.argv[2])
b = [r[0] * 10 for r in by]
n30 = min(range(len(bx)), key=lambda i: abs(bx[i] - 30.0)) + 1
m1 = sum(b[:n30]) / n30
m2 = sum(b[-n30:]) / n30
print("== Cα RMSD（A）均值 %.3f  SD %.3f  首30ns %.3f  末30ns %.3f  漂移 %+.3f"
      % (sum(b) / len(b), (sum((x - sum(b) / len(b)) ** 2 for x in b) / len(b)) ** 0.5, m1, m2, m2 - m1))

lx, ly = rd(sys.argv[3])
lg = [r[0] * 10 for r in ly]
mean = sum(lg) / len(lg)
sd = (sum((x - mean) ** 2 for x in lg) / len(lg)) ** 0.5
print("== 配体重原子 RMSD（A）均值 %.3f  SD %.3f  范围 %.2f-%.2f"
      % (mean, sd, min(lg), max(lg)))

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""算蛋白-配体重原子接触与埋藏（用于口袋占据核查）。
用法: python3 pocket_check.py out.gro 蛋白原子数 配体起 配体止
"""
import math
import sys

path, nprot, lg0, lg1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])

L = open(path).read().splitlines()
i = 0
frames = []
while i < len(L):
    try:
        n = int(L[i + 1])
    except (ValueError, IndexError):
        break
    frames.append(L[i + 2:i + 2 + n])
    i += 2 + n + 1
at = frames[-1]


def heavy(l):
    a = l[10:15].strip()
    return not (a.startswith("H") or (len(a) > 1 and a[0].isdigit() and a[1] == "H"))


def pos(l):
    return [float(l[20 + 8 * k:28 + 8 * k]) for k in range(3)]


P = [(k, pos(l)) for k, l in enumerate(at[:nprot], 1) if heavy(l)]
Q = [(k, pos(l)) for k, l in enumerate(at[lg0 - 1:lg1], lg0) if heavy(l)]

CO = 0.40  # 4.0 A
pairs = 0
buried = 0
res = {}
for _, q in Q:
    hit = False
    for k, p in P:
        if math.dist(p, q) < CO:
            pairs += 1
            hit = True
            rk = (int(at[k - 1][0:5]), at[k - 1][5:10].strip())
            res[rk] = res.get(rk, 0) + 1
    if hit:
        buried += 1

print("%s  末帧" % path.split("/")[-1])
print("  蛋白-配体重原子对 4 A 内 %d；埋藏配体重原子 %d/%d；接触残基 %d"
      % (pairs, buried, len(Q), len(res)))
print("  " + " ".join("%s%d" % (v, n) for (i2, v), n in sorted(res.items())))

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成核心区 Cα 索引组（按 resid 范围）。
用法: python3 make_core_ca.py in.gro 起点 resid 终点 resid out.ndx [组名]
"""
import sys

src, r0, r1, dst = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
name = sys.argv[5] if len(sys.argv) > 5 else "CoreCA"

L = open(src).read().splitlines()
n = int(L[1])
ids = []
for l in L[2:2 + n]:
    try:
        res = int(l[0:5])
    except ValueError:
        continue
    if r0 <= res <= r1 and l[10:15].strip() == "CA":
        ids.append(int(l[15:20]))

with open(dst, "w") as fh:
    fh.write("[ %s ]\n" % name)
    for i in range(0, len(ids), 15):
        fh.write(" ".join("%5d" % x for x in ids[i:i + 15]) + "\n")
print("resid %d-%d 的 Cα：%d 个" % (r0, r1, len(ids)))

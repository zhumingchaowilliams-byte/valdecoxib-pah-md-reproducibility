#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""按残基名从 .gro 生成配体重原子索引组（排除氢）。
用法: python3 make_lig_ndx.py in.gro RESNAME out.ndx [组名]
"""
import sys

src, res, dst = sys.argv[1], sys.argv[2], sys.argv[3]
name = sys.argv[4] if len(sys.argv) > 4 else "LIG"

L = open(src).read().splitlines()
n = int(L[1])
ids = []
for l in L[2:2 + n]:
    rn = l[5:10].strip()
    an = l[10:15].strip()
    num = int(l[15:20])
    if rn != res:
        continue
    # 氢：H 开头，或 1H/2H 这类数字前缀
    if an.startswith("H") or (len(an) > 1 and an[0].isdigit() and an[1] == "H"):
        continue
    # 金属：Zn 可能被并进配体残基（val_ca2 的 COX 残基内含 ZN），必须排除
    if an.upper() in ("ZN", "ZN2", "ZN1") or an.upper().startswith("ZN"):
        continue
    ids.append(num)

with open(dst, "w") as fh:
    fh.write("[ %s ]\n" % name)
    for i in range(0, len(ids), 15):
        fh.write(" ".join("%5d" % x for x in ids[i:i + 15]) + "\n")
print("%s: %d 个重原子 -> %s" % (res, len(ids), dst))

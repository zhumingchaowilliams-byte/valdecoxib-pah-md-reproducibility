#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_index.py —— 由 gro 生成 Solute / Solvent 两个索引组

tc-grps = Solute Solvent 需要与索引组名严格匹配。默认索引组里没有这两个名字，
必须自己写。判据：SOL / NA / CL 归溶剂，其余归溶质（含配体与 Zn）。
"""
import sys

gro, out = sys.argv[1], sys.argv[2]
L = open(gro).read().splitlines()
n = int(L[1])
atoms = L[2:2 + n]

SOLVENT = {"SOL", "NA", "CL", "HOH", "WAT"}
solute, solvent = [], []
for i, l in enumerate(atoms, start=1):
    res = l[5:10].strip().upper()
    (solvent if res in SOLVENT else solute).append(i)

with open(out, "w") as fh:
    for name, idx in (("Solute", solute), ("Solvent", solvent)):
        fh.write("[ %s ]\n" % name)
        for k in range(0, len(idx), 15):
            fh.write("".join("%6d" % j for j in idx[k:k + 15]) + "\n")
        fh.write("\n")
print("Solute %d，Solvent %d，共 %d" % (len(solute), len(solvent), n))

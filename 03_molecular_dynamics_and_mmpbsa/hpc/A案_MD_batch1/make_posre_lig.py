#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_posre_lig.py —— 生成配体位置限制，可排除指定原子

Eto 壁体系要让 O1/O2 在壁上自由外移，而配体其余重原子保持在方案 C 设计位姿，
因此限制集必须剔除 O1/O2（ETO 局部序号 22、23）。
"""
import sys

n_atoms, out = int(sys.argv[1]), sys.argv[2]
skip = set(int(x) for x in sys.argv[3:])
head = ["[ position_restraints ]\n",
        ";  atom  type      fx      fy      fz\n"]
body = ["%6d     1    1000    1000    1000\n" % i
        for i in range(1, n_atoms + 1) if i not in skip]
open(out, "w").writelines(head + body)
print("写入 %s：%d 个原子受限，排除 %s" % (out, n_atoms - len(skip), sorted(skip)))

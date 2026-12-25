#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""add_zn_wall.py —— 给 Zn···O(磺酰) 加单向排斥壁

为什么不用 funct 10
--------------------
GROMACS 的 "Restr. Pot."（funct 10）在 [ bonds ] 里只接受上界语义：实测把两原子
放在 b0 之内（0.20 nm）与之外（0.50 nm），能量恒为 0，无法作为"r 小于下限时排斥"
的壁。要下界排斥只能走 [ distance_restraints ]（需要同一 moleculetype），与
"ETO 保持独立 moleculetype" 冲突。

实现方式
--------
用 [ nonbond_params ] 给 Zn 与 GAFF 的磺酰氧类型 o 单独指定 LJ 参数：
  sigma = 0.40 nm, epsilon = 0.09 kJ/mol
在 r = 0.261 nm 处排斥力与 Zn(+2) 对 o(-0.6558) 的库仑吸引力精确平衡；
r > 0.30 nm 时壁几乎不施加作用，r < 0.26 nm 时排斥迅速压过吸引。
势阱深度 0.09 kJ/mol（约 0.035 kT），远离 2.6 Å 区间，实际等价纯排斥。
全体系只有 Eto 的 O1/O2 属于 o 类型，Zn 只有一个，故只影响这两对。
"""
import sys

top, out = sys.argv[1], sys.argv[2]
SIGMA, EPS = 0.40, 0.09

lines = open(top).read().splitlines(True)
idx = next(i for i, l in enumerate(lines)
           if l.strip().lower().startswith("[ moleculetype"))
block = [
    "\n; ===== Zn···O(磺酰) 单向排斥壁（add_zn_wall.py 生成）=====\n",
    "; 目的：阻止非极化 Zn(+2) 把中性甲砜氧拽成伪配位。\n",
    "; 手段：仅改 Zn 与 GAFF 类型 o 的 LJ 参数，不加键、角、位置约束。\n",
    "; 参数：sigma = %.2f nm, epsilon = %.2f kJ/mol；平衡点 r = 0.261 nm。\n"
    % (SIGMA, EPS),
    "; 影响范围：仅 Zn–O1、Zn–O2 两对（体系中唯一的 Zn/o 组合）。\n",
    "[ nonbond_params ]\n",
    ";  i     j   func     sigma       epsilon\n",
    "   Zn     o     1   %.5e   %.5e\n" % (SIGMA, EPS),
    "\n",
]
open(out, "w").write("".join(lines[:idx] + block + lines[idx:]))
print("已写入 %s（插入点：第 %d 行前）" % (out, idx + 1))
print("sigma = %.2f nm, epsilon = %.2f kJ/mol, 平衡点 0.261 nm" % (SIGMA, EPS))

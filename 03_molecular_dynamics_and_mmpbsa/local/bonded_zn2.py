#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""bonded_zn2.py —— Zn 配位中心键合模型（补齐 1-2 与 1-3 排除）

首版只排除了四条 Zn–N（1-2），结果 Zn–N1 在 10 ns 内被压到 1.81 Å（末帧 1.71），
偏离晶体值 1.915 达 0.10 以上。原因不是 1-2 漏排，而是 **1-3 漏排**：

  Zn(+2) 与磺酰胺 S(+1.51) 相距仅 3.08 Å，未屏蔽库仑排斥约 1365 kJ/mol，
  把 S 推离锌；S–N 键长固定，N 又被 funct 6 拴住，于是 N 只能向锌压缩。

因此本版把 Zn 的 1-2 与全部 1-3 邻居一并排除：
  配体侧：N1（1-2）、S1 / O1 / O2 / N1 上的 H（1-3）
  蛋白侧：三个配位氮（1-2）及其各自的重原子邻居（1-3）
排除后 Zn 与配位原子的相互作用只由键合项描述，不再有虚假的强库仑。

用法：
  python bonded_zn2.py <gro> <out.itp> <zn> <lig_n> <his_n1> <his_n2> <his_n3>
"""
import math
import sys

K_BOND = 41840.0    # kJ/mol/nm^2，100 kcal/mol/A^2
K_ANG = 125.5       # kJ/mol/rad^2，30 kcal/mol/rad^2
BOND_FUNCT = 6      # GROMACS 拒绝在 intermolecular_interactions 里用 funct 1


def read_gro(path):
    lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
    n = int(lines[1])
    d = {}
    for i, line in enumerate(lines[2:2 + n], start=1):
        d[i] = (float(line[20:28]), float(line[28:36]), float(line[36:44]))
    return d


def dist(a, b):
    return math.dist(a, b)


def angle(a, b, c):
    u = [a[k] - b[k] for k in range(3)]
    v = [c[k] - b[k] for k in range(3)]
    cos = sum(u[k] * v[k] for k in range(3)) / (
        math.sqrt(sum(x * x for x in u)) * math.sqrt(sum(x * x for x in v)))
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def main():
    gro, out = sys.argv[1], sys.argv[2]
    zn = int(sys.argv[3])
    partners = [int(v) for v in sys.argv[4:]]
    if len(partners) != 4:
        sys.exit("需要 1 个配体氮 + 3 个组氨酸氮，共 4 个原子序号")

    xyz = read_gro(gro)
    zn_xyz = xyz[zn]

    # 1-3：1-2 原子的所有成键邻居（距离 < 0.18 nm），去掉 Zn 自身与 1-2 自身
    excl = set()
    for p in partners:
        excl.add((zn, p))
    n13 = []
    for p in partners:
        for q in range(1, len(xyz) + 1):
            if q == zn or q == p or q in partners:
                continue
            if dist(xyz[p], xyz[q]) < 0.18:
                excl.add((zn, q))
                n13.append((p, q))

    bonds = [(zn, p, dist(zn_xyz, xyz[p])) for p in partners]
    pairs = [(partners[a], partners[b]) for a in range(4) for b in range(a + 1, 4)]

    L = ["; Zn2+ 键合配位模型（含 1-2 与 1-3 排除），bonded_zn2.py 生成",
         "; 原子编号为全体系 1-based，与复合物前 4086 个原子一致",
         "[ intermolecular_interactions ]", "", "[ exclusions ]", ";  ai    aj"]
    for a, b in sorted(excl):
        L.append("%6d %6d" % (a, b))
    L += ["", "[ bonds ]", ";  ai    aj  funct     b0        kb"]
    for a, b, b0 in bonds:
        L.append("%6d %6d  %4d  %.5f  %.1f" % (a, b, BOND_FUNCT, b0, K_BOND))
    L += ["", "[ angles ]", ";  ai    aj    ak  funct    th0      kth"]
    for i, j in pairs:
        L.append("%6d %6d %6d      1  %.3f  %.1f"
                 % (i, zn, j, angle(xyz[i], zn_xyz, xyz[j]), K_ANG))

    open(out, "w", encoding="utf-8").write("\n".join(L) + "\n")

    print("排除对共 %d 组（1-2 四组 + 1-3 %d 组）" % (len(excl), len(n13)))
    print("1-3 明细（1-2 原子 -> 其成键邻居）：")
    for p, q in n13:
        print("  Zn–%d（经 %d）  距离 %.3f nm" % (q, p, dist(zn_xyz, xyz[q])))
    print("Zn–N 键：")
    for a, b, b0 in bonds:
        print("  Zn–%d  b0 %.4f nm" % (b, b0))
    print("写出 %s" % out)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""bonded_zn.py —— 为 Zn2+ 配位中心生成键合模型（GROMACS intermolecular_interactions）

为什么需要：amber99sb-ildn 的 Zn2+ 是 Li/Merz 类非键水合模型（σ=0.196 nm，ε=0.0523
kJ/mol），对磺酰胺阴离子 N（AM1-BCC −1.25 e）几乎没有排斥壁。10 ns 试点实测
Zn–N(配体) 被拉到 1.75 Å，同时两条 Zn–His 键张到 4.6 Å 以上，四面配位解体。
处置不是延长模拟，而是把四条配位键显式写成键合项：

  1. 排除 Zn–N 之间原有的非键作用（否则静电继续把体系往塌缩方向拽）
  2. 加 Zn–N 键，b0 取晶体实测值
  3. 加 N–Zn–N 角，th0 取晶体实测值

参数来源：键与角的力常数按 Amber 金属中心键合模型的常用量级取
（键 100 kcal·mol⁻¹·Å⁻²，角 30 kcal·mol⁻¹·rad⁻²），b0/th0 全部取自本体系晶体几何，
不引入外部拟合值。这是**转移参数**，不是 QM 拟合，须在方法中写明。

用法：
  python bonded_zn.py complex.gro index.ndx zn_bonded.itp
"""
import math
import sys

ZN = 4086          # 复合物中 Zn 的原子序号（1-based）
LIG_N = 4054       # 伐地考昔磺酰胺 N1
HIS_N = [1434, 1471, 1815]

K_BOND = 41840.0   # kJ/mol/nm^2，即 100 kcal/mol/A^2
# 键必须用 funct 6（restraint potential）。GROMACS 2026 拒绝在
# [ intermolecular_interactions ] 里放 funct 1 的化学键，报
# "can not contain chemically bonding interactions"；funct 6 允许。
BOND_FUNCT = 6
K_ANG = 125.5      # kJ/mol/rad^2，即 30 kcal/mol/rad^2


def read_gro(path):
    lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
    n = int(lines[1])
    xyz = {}
    for i, line in enumerate(lines[2:2 + n], start=1):
        xyz[i] = (float(line[20:28]), float(line[28:36]), float(line[36:44]))   # gro 已是 nm
    return xyz


def vec(a, b):
    return [b[k] - a[k] for k in range(3)]


def norm(v):
    return math.sqrt(sum(x * x for x in v))


def dist(a, b):
    return norm(vec(a, b))


def angle(a, b, c):
    u, v = vec(b, a), vec(b, c)
    cos = sum(u[k] * v[k] for k in range(3)) / (norm(u) * norm(v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def main():
    gro, ndx, out = sys.argv[1], sys.argv[2], sys.argv[3]
    xyz = read_gro(gro)
    zn = xyz[ZN]

    # index.ndx 里存的原子序号是 1-based，与复合物一致；此处只做一致性核对
    txt = open(ndx, encoding="utf-8", errors="replace").read()
    for need in ("[ ZN ]", "[ LIG_N ]", "[ HIS_N ]"):
        if need not in txt:
            sys.exit("index.ndx 缺组 %s" % need)

    partners = HIS_N + [LIG_N]
    d = [dist(zn, xyz[i]) for i in partners]

    lines = ["; Zn2+ 键合配位模型，由 bonded_zn.py 生成",
             "; 原子编号为全体系 1-based，与 complex.gro / ions.gro 前 4086 个原子一致",
             "[ intermolecular_interactions ]", "",
             "[ exclusions ]", ";  ai    aj"]
    for i in partners:
        lines.append("%6d %6d" % (ZN, i))

    lines += ["", "[ bonds ]", ";  ai    aj  funct     b0        kb"]
    for i, b0 in zip(partners, d):
        lines.append("%6d %6d  %4d  %.5f  %.1f" % (ZN, i, BOND_FUNCT, b0, K_BOND))

    lines += ["", "[ angles ]", ";  ai    aj    ak  funct    th0      kth"]
    pairs = [(partners[a], partners[b]) for a in range(4) for b in range(a + 1, 4)]
    for i, j in pairs:
        th = angle(xyz[i], zn, xyz[j])
        lines.append("%6d %6d %6d      1  %.3f  %.1f" % (i, ZN, j, th, K_ANG))

    with open(out, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")

    print("配位距离（晶体态，nm）：")
    for i, v in zip(partners, d):
        print("  Zn–%d  %.4f" % (i, v))
    print("N–Zn–N 角（度）：")
    for i, j in pairs:
        print("  %d–Zn–%d  %.1f" % (i, j, angle(xyz[i], zn, xyz[j])))
    print("写出 %s（4 键、6 角、4 组排除）" % out)


if __name__ == "__main__":
    main()

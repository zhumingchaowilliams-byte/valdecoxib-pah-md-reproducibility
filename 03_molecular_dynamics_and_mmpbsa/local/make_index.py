#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_index.py —— 生成试点分析用 index.ndx

组：
  Solute   蛋白 + 配体 + Zn（用于控温分组，避免溶剂与溶质串温）
  Solvent  水与离子
  ZN       催化 Zn2+
  LIG_N    配体磺酰胺氮
  HIS_N    实际距 Zn 约 2 Å 的三个配位组氨酸氮（按距离现场判定，不硬编码残基号）
  CORD     HIS_N + LIG_N，供 gmx pairdist 一次算出四条 Zn 配位距离

用法： python make_index.py <solvated.gro> <n_solute.txt> <out.ndx>
"""
import sys
import math


def read_gro(path):
    lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
    n = int(lines[1])
    atoms = []
    for line in lines[2:2 + n]:
        resname = line[5:10].strip()
        name = line[10:15].strip()
        xyz = (float(line[20:28]) / 10.0, float(line[28:36]) / 10.0, float(line[36:44]) / 10.0)  # nm
        atoms.append((resname, name, xyz))
    return atoms


def main():
    gro, nfile, out = sys.argv[1], sys.argv[2], sys.argv[3]
    atoms = read_gro(gro)
    n_sol = int(open(nfile).read().split()[0])
    if n_sol > len(atoms):
        sys.exit("n_solute %d 超过总原子 %d" % (n_sol, len(atoms)))

    zn_idx = None
    lig_n = None
    for i in range(n_sol):
        rn, nm, _ = atoms[i]
        if rn == "ZN":
            zn_idx = i
        elif rn == "COX" and nm == "N1":
            lig_n = i
    if zn_idx is None or lig_n is None:
        sys.exit("未定位到 Zn（%s）或配体 N1（%s）" % (zn_idx, lig_n))
    zn_xyz = atoms[zn_idx][2]

    his = []
    for i in range(n_sol):
        rn, nm, xyz = atoms[i]
        if rn in ("HID", "HIE", "HIP") and nm in ("NE2", "ND1"):
            d = math.dist(xyz, zn_xyz)
            if d < 0.24:      # 2.4 Å
                his.append((d, i, rn, nm))
    his.sort()
    if len(his) < 3:
        sys.exit("配位组氨酸氮不足 3 个：%s" % his)
    his = his[:3]
    print("Zn 原子序号 %d；配体 N1 序号 %d；配位氮：%s"
          % (zn_idx + 1, lig_n + 1,
             ", ".join("%s-%s(%.2f Å)" % (r, n, d * 10.0) for d, _, r, n in his)))

    def w(fh, name, ids):
        fh.write("[ %s ]\n" % name)
        for k in range(0, len(ids), 15):
            fh.write(" ".join("%5d" % (i + 1) for i in ids[k:k + 15]) + "\n")

    with open(out, "w", encoding="utf-8") as fh:
        w(fh, "Solute", list(range(n_sol)))
        w(fh, "Solvent", list(range(n_sol, len(atoms))))
        w(fh, "ZN", [zn_idx])
        w(fh, "LIG_N", [lig_n])
        w(fh, "HIS_N", [i for _, i, _, _ in his])
        w(fh, "CORD", [i for _, i, _, _ in his] + [lig_n])
    print("写出 %s（%d 个原子，Solute %d）" % (out, len(atoms), n_sol))


if __name__ == "__main__":
    main()

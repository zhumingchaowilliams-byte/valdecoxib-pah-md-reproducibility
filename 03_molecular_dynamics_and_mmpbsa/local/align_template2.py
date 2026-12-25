#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""align_template2.py —— 方案 C v2：以 Zn–N 配位矢量为轴锚定叠合

v1（五点 Kabsch）失败的原因：把磺胺四原子与 Zn 一起最小二乘，权重被 Zn 拉偏，
配体主体翻进蛋白内部（21 个原子 <2.0 Å，最近 0.33 Å）。J92 的磺胺相对 Zn 的
取向与伐地考昔本来就不同，硬拟合五点会扭曲。

v2 做法：
  1. 平移：模板磺胺 N → 目标磺胺 N
  2. 旋转：模板 (Zn−N) 方向 → 目标 (Zn−N) 方向（最小旋转，Rodrigues）
  3. 绕该轴扫描 θ，逐个算位阻与口袋契合，取最优
这样配位矢量严格对齐，配体主体绕配位轴自由选取朝向，不被 Zn 的权重带偏。
叠合后 N–Zn 距离保留模板值（1.912 Å），与目标实验值（CA12 1.961、CA4 2.029）
相差 0.05–0.12 Å，进 MD 时用各靶点自己的 b0 修正。

用法：
  python align_template2.py --template tpl.sdf --target tgt.sdf \
      --target-zn x y z --receptor rec.pdb --out out.sdf
"""
import argparse
import math
import sys

import numpy as np
from rdkit import Chem

SULF = "[#16](=[#8])(=[#8])-[#7]"


def sulfonamide_n(mol):
    patt = Chem.MolFromSmarts(SULF)
    hits = mol.GetSubstructMatches(patt)
    if not hits:
        sys.exit("未找到磺酰胺 S(=O)(=O)-N")
    for h in hits:                       # 优先伯磺胺（N 上两个氢）
        n = mol.GetAtomWithIdx(h[3])
        if sum(1 for a in n.GetNeighbors() if a.GetSymbol() == "H") >= 2:
            return h
    return hits[0]


def xyz(mol, i):
    p = mol.GetConformer().GetAtomPosition(i)
    return np.array([p.x, p.y, p.z])


def rodrigues(a, b):
    """把单位向量 a 转到 b 的旋转矩阵"""
    a = a / np.linalg.norm(a)
    b = b / np.linalg.norm(b)
    v = np.cross(a, b)
    c = float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-8:
        return np.eye(3) if c > 0 else -np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx / (1.0 + c)


def axis_rot(axis, th):
    axis = axis / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * (K @ K)


def read_heavy(pdb):
    out = []
    for line in open(pdb, encoding="utf-8", errors="replace"):
        if not line.startswith("ATOM"):
            continue
        if line[21] != "A":
            continue
        if line[76:78].strip().upper() == "H":
            continue
        out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--template", required=True)
    ap.add_argument("--template-zn", nargs=3, type=float, required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--target-zn", nargs=3, type=float, required=True)
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--step", type=float, default=2.0)
    a = ap.parse_args()

    tpl = Chem.MolFromMolFile(a.template, removeHs=False, sanitize=True)
    tgt = Chem.MolFromMolFile(a.target, removeHs=False, sanitize=True)
    ti, gi = sulfonamide_n(tpl), sulfonamide_n(tgt)
    zn = np.array(a.target_zn, dtype=float)

    n_t, s_t = xyz(tpl, ti[3]), xyz(tpl, ti[0])
    n_g, s_g = xyz(tgt, gi[3]), xyz(tgt, gi[0])
    zn_t = np.array(a.template_zn, dtype=float)
    d_tpl = float(np.linalg.norm(zn_t - n_t))
    print("模板磺胺 S%d O%d O%d N%d；目标 S%d O%d O%d N%d"
          % (ti + gi))
    print("目标晶体 N–Zn %.3f Å；模板 N–Zn %.3f Å" % (np.linalg.norm(zn - n_g), d_tpl))

    # 1) 平移 + 2) 旋转，使模板 (Zn−N) 方向对齐目标 (Zn−N) 方向
    u_t = (zn_t - n_t) / np.linalg.norm(zn_t - n_t)
    u_g = (zn - n_g) / np.linalg.norm(zn - n_g)
    R0 = rodrigues(u_t, u_g)          # 列向量约定：R0 @ u_t = u_g

    prot = read_heavy(a.receptor)
    lig_heavy = [i for i, at in enumerate(tpl.GetAtoms()) if at.GetSymbol() != "H"]
    tgt_heavy = np.array([xyz(tgt, i) for i, at in enumerate(tgt.GetAtoms())
                          if at.GetSymbol() != "H"])

    best = None
    for k in range(int(360 / a.step)):
        th = math.radians(k * a.step)
        # 列向量约定：P = R0 @ A @ (x - n_t) + n_g
        # A 绕通过 N、方向 u_t 的轴旋转，因此 n_t 不动、zn_t 始终落在 u_g 方向上
        R = R0 @ axis_rot(u_t, th)
        T = n_g - R @ n_t
        P = (R @ np.array([xyz(tpl, i) for i in lig_heavy]).T).T + T
        d = np.sqrt(((P[:, None, :] - prot[None, :, :]) ** 2).sum(2))
        dmin = d.min(1)
        n_clash = int((dmin < 2.0).sum())
        # 口袋契合：配体原子距目标晶体配体 4.5 Å 以内的比例
        dd = np.sqrt(((P[:, None, :] - tgt_heavy[None, :, :]) ** 2).sum(2))
        frac = float((dd.min(1) < 4.5).mean())
        s_dev = float(np.linalg.norm((R @ s_t + T) - s_g))
        score = n_clash * 10.0 + (1.0 - frac) * 20.0 + s_dev
        if best is None or score < best[0]:
            best = (score, k * a.step, n_clash, frac, s_dev, float(dmin.min()),
                    float(dmin.mean()), R, T)

    score, ang, n_clash, frac, s_dev, dmin_min, dmin_mean, R, T = best
    print("最优绕轴角 %.0f°：位阻原子 %d 个（<2.0 Å），最近 %.2f Å，平均 %.2f Å"
          % (ang, n_clash, dmin_min, dmin_mean))
    print("  落在目标配体 4.5 Å 内的配体原子比例 %.0f%%，磺胺 S 偏差 %.2f Å"
          % (100 * frac, s_dev))
    zn_fit = R @ zn_t + T
    print("  叠合后 Zn 与目标 Zn 偏差 %.2f Å（N–Zn 保持模板值 %.3f）"
          % (float(np.linalg.norm(zn_fit - zn)), d_tpl))

    m = Chem.RWMol(tpl)
    conf = m.GetConformer()
    for i in range(m.GetNumAtoms()):
        v = R @ xyz(tpl, i) + T
        conf.SetAtomPosition(i, (float(v[0]), float(v[1]), float(v[2])))
    Chem.MolToMolFile(m.GetMol(), a.out)
    print("写出 %s" % a.out)

    with open("align_report.tsv", "w", encoding="utf-8") as fh:
        fh.write("angle_deg\tn_clash_lt2A\tmin_dist_A\tmean_min_dist_A\tfrac_in_pocket\ts_dev_A\tzn_dev_A\n")
        fh.write("%.0f\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\n"
                 % (ang, n_clash, dmin_min, dmin_mean, frac, s_dev,
                    float(np.linalg.norm(zn_fit - zn))))


if __name__ == "__main__":
    main()

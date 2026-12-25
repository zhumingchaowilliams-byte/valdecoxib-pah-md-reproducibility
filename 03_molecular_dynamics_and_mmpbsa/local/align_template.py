#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""align_template.py —— 方案 C：以 2AW1 伐地考昔构象为模板，锚定叠合到 CA12 / CA4

锚点取五点：磺酰胺 S、N、两个 O，再加催化 Zn2+ 的位置。
只用四个磺胺原子叠合会让配体的其余部分绕 S–N 轴自由旋转，
把 Zn 一起放进最小二乘，才能同时锁住"磺胺基朝向"与"配位矢量朝向"。

用法：
  python align_template.py --template tpl.sdf --template-zn x y z \
                           --target tgt.sdf --target-zn x y z --out out.sdf
输出：
  out.sdf        叠合后的模板配体（保留显式氢与形式电荷）
  align_report.tsv  五点拟合 RMSD、Zn–N、与目标受体的最近重原子距离
"""
import argparse
import sys

import numpy as np
from rdkit import Chem

SULF = "[#16](=[#8])(=[#8])-[#7]"


def sulfonamide_atoms(mol):
    """返回 (S, O1, O2, N) 的原子序号；优先取 N 上带两个氢的伯磺胺。"""
    patt = Chem.MolFromSmarts(SULF)
    hits = mol.GetSubstructMatches(patt)
    if not hits:
        sys.exit("未找到 S(=O)(=O)-N")
    best = None
    for h in hits:
        n = mol.GetAtomWithIdx(h[3])
        nh = sum(1 for a in n.GetNeighbors() if a.GetSymbol() == "H")
        if nh >= 2:
            return h
        if best is None:
            best = h
    return best


def coords(mol, ids):
    conf = mol.GetConformer()
    return np.array([[conf.GetAtomPosition(i).x,
                      conf.GetAtomPosition(i).y,
                      conf.GetAtomPosition(i).z] for i in ids])


def kabsch(P, Q):
    """把 P 叠到 Q，返回旋转 R 与平移 t（Q ≈ P R + t）"""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, qc - pc @ R


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--template", required=True)
    ap.add_argument("--template-zn", nargs=3, type=float, required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--target-zn", nargs=3, type=float, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--receptor", help="目标受体 PDB，用于位阻检查（可选）")
    a = ap.parse_args()

    tpl = Chem.MolFromMolFile(a.template, removeHs=False, sanitize=True)
    tgt = Chem.MolFromMolFile(a.target, removeHs=False, sanitize=True)
    if tpl is None or tgt is None:
        sys.exit("SDF 读取失败")

    ti = sulfonamide_atoms(tpl)
    gi = sulfonamide_atoms(tgt)
    print("模板磺胺原子 S%d O%d O%d N%d" % ti)
    print("目标磺胺原子 S%d O%d O%d N%d" % gi)

    P = np.vstack([coords(tpl, ti), np.array(a.template_zn, dtype=float)])
    Q = np.vstack([coords(tgt, gi), np.array(a.target_zn, dtype=float)])

    R, t = kabsch(P, Q)
    fitted = P @ R + t
    rmsd = float(np.sqrt(((fitted - Q) ** 2).sum(1).mean()))
    d_sulf = [float(np.linalg.norm(fitted[k] - Q[k])) for k in range(4)]
    print("五点（磺胺 4 原子 + Zn）拟合 RMSD %.3f Å" % rmsd)
    print("  各点残差 S %.2f  O %.2f  O %.2f  N %.2f Å"
          % (d_sulf[0], d_sulf[1], d_sulf[2], d_sulf[3]))
    zn_n = float(np.linalg.norm(fitted[4] - fitted[3]))
    print("  叠合后 Zn–N %.3f Å（目标晶体 D–Zn–N 参考由 target 自带）" % zn_n)

    # 整体变换模板配体
    m = Chem.RWMol(tpl)
    conf = m.GetConformer()
    for i in range(m.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        v = np.array([p.x, p.y, p.z]) @ R + t
        conf.SetAtomPosition(i, (float(v[0]), float(v[1]), float(v[2])))
    out = m.GetMol()
    Chem.MolToMolFile(out, a.out)
    print("写出 %s" % a.out)

    clash = ""
    if a.receptor:
        prot = []
        for line in open(a.receptor, encoding="utf-8", errors="replace"):
            if line.startswith(("ATOM", "HETATM")):
                if line[76:78].strip().upper() in ("H",):
                    continue
                if line[17:20].strip().upper() in ("HOH", "ZN", "ZN2"):
                    continue
                prot.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        prot = np.array(prot)
        lig = coords(out, [i for i, at in enumerate(out.GetAtoms())
                           if at.GetSymbol() != "H"])
        d = np.sqrt(((lig[:, None, :] - prot[None, :, :]) ** 2).sum(2))
        n_clash = int((d.min(1) < 2.0).sum())
        print("与目标受体最近重原子距离 %.2f Å，<2.0 Å 的配体原子 %d 个"
              % (float(d.min()), n_clash))
        clash = "%d" % n_clash

    with open("align_report.tsv", "w", encoding="utf-8") as fh:
        fh.write("five_point_rmsd_A\tzn_n_A\tclash_atoms_lt2A\n")
        fh.write("%.3f\t%.3f\t%s\n" % (rmsd, zn_n, clash))
    print("写出 align_report.tsv")


if __name__ == "__main__":
    main()

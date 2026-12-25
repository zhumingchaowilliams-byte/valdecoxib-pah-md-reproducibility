#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""prep_ligand_zn.py —— 碳酸酐酶配体的 Zn 感知去质子化

与 prep_ligand.py 的差别：
  1. 去质子化时不是随便删一个 N–H，而是删**指向 Zn2+ 的那个氢**，
     保留背向 Zn2+ 的 N–H，避免剩余氢与金属产生立体冲突；
  2. 去质子化后锁 noImplicit，防止 RDKit 在 AddHs 时把氢补回去（否则会得到
     NH2 且形式电荷 -1 的非法物种）；
  3. 写出前核对净电荷、重原子数、N–Zn 距离，全部打印留痕。

用法：
  python prep_ligand_zn.py in.sdf out.sdf <zn_x> <zn_y> <zn_z> anion|neutral
"""
import sys
import math
from rdkit import Chem


def sulfonamide_n(mol):
    patt = Chem.MolFromSmarts("[#16](=[#8])(=[#8])-[#7]")
    hits = mol.GetSubstructMatches(patt)
    return hits[0][3] if hits else None


def main():
    src, dst = sys.argv[1], sys.argv[2]
    zn = tuple(float(v) for v in sys.argv[3:6])
    mode = sys.argv[6]

    mol = Chem.MolFromMolFile(src, removeHs=False, sanitize=True)
    if mol is None:
        sys.exit("读入失败：%s" % src)
    mol = Chem.AddHs(mol, addCoords=True)

    info = []
    if mode == "anion":
        idx = sulfonamide_n(mol)
        if idx is None:
            sys.exit("未找到磺酰胺 S(=O)(=O)-N")
        conf = mol.GetConformer()
        n_at = mol.GetAtomWithIdx(idx)
        pn = conf.GetAtomPosition(idx)
        info.append("磺酰胺 N 原子序号 %d，N–Zn 起始 %.3f Å"
                    % (idx, math.dist((pn.x, pn.y, pn.z), zn)))
        hs = [a.GetIdx() for a in n_at.GetNeighbors() if a.GetSymbol() == "H"]
        if not hs:
            sys.exit("磺酰胺 N 上没有可去质子化的氢")
        d = []
        for h in hs:
            p = conf.GetAtomPosition(h)
            d.append((math.dist((p.x, p.y, p.z), zn), h))
        d.sort()
        drop = d[0][1]
        info.append("N 上共 %d 个氢，到 Zn 距离 %s；删除最近者原子序号 %d（%.2f Å）"
                    % (len(hs), ", ".join("%.2f" % v for v, _ in d), drop, d[0][0]))

        rw = Chem.RWMol(mol)
        rw.RemoveAtom(drop)
        m2 = rw.GetMol()
        # 重排后 N 的序号
        n_new = idx if idx < drop else idx - 1
        at = m2.GetAtomWithIdx(n_new)
        at.SetFormalCharge(-1)
        at.SetNoImplicit(True)
        # 剩余的那个氢是真实的三维原子（H 显式成键），不能再额外记数
        at.SetNumExplicitHs(0)
        Chem.SanitizeMol(m2)
        mol = m2
        info.append("去质子化后 N 形式电荷 %+d，显式氢 %d"
                    % (at.GetFormalCharge(), at.GetTotalNumHs()))
    elif mode != "neutral":
        sys.exit("mode 只能是 anion 或 neutral")

    Chem.MolToMolFile(mol, dst)
    chg = Chem.GetFormalCharge(mol)
    print("\n".join(info))
    print("%s -> %s  净电荷 %+d  重原子 %d  总原子 %d"
          % (src, dst, chg, mol.GetNumHeavyAtoms(), mol.GetNumAtoms()))


if __name__ == "__main__":
    main()

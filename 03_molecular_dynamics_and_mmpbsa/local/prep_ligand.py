#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""prep_ligand.py —— 受试配体制备（质子化态显式控制）

规则（朱老师 2026-12-07 定）：
  进入碳酸酐酶口袋的伯磺酰胺药物 -> 去质子化磺酰胺阴离子（-SO2NH-，净电荷 -1）
  甲磺酰基阴性对照（依托考昔）    -> 保持中性（电荷 0），无去质子化位点

做法：读入晶体构象 SDF（保留键级与坐标），补氢，找到磺酰胺 S(=O)(=O)-N，
去掉该 N 上的一个氢并把形式电荷置 -1，写出带显式氢的 SDF 供 antechamber 用。

用法：
  python prep_ligand.py in.sdf out.sdf anion|neutral
"""
import sys
from rdkit import Chem
from rdkit.Chem import AllChem


def find_sulfonamide_n(mol):
    patt = Chem.MolFromSmarts("[#16](=[#8])(=[#8])-[#7]")
    hits = mol.GetSubstructMatches(patt)
    if not hits:
        return None
    return hits[0][3]          # 第三位是 N


def main(src, dst, mode):
    mol = Chem.MolFromMolFile(src, removeHs=False, sanitize=True)
    if mol is None:
        sys.exit("读入失败：%s" % src)
    mol = Chem.AddHs(mol, addCoords=True)
    if mode == "anion":
        idx = find_sulfonamide_n(mol)
        if idx is None:
            sys.exit("未找到磺酰胺 S(=O)(=O)-N")
        n = mol.GetAtomWithIdx(idx)
        hs = [a.GetIdx() for a in n.GetNeighbors() if a.GetSymbol() == "H"]
        if not hs:
            sys.exit("磺酰胺 N 上没有可去质子化的氢，请检查输入结构")
        rw = Chem.RWMol(mol)
        rw.RemoveAtom(hs[0])
        m2 = rw.GetMol()
        Chem.SanitizeMol(m2)
        n2 = m2.GetAtomWithIdx(idx if idx < hs[0] else idx - 1)
        n2.SetFormalCharge(-1)
        mol = Chem.AddHs(m2, addCoords=True)
    elif mode != "neutral":
        sys.exit("mode 只能是 anion 或 neutral")

    Chem.MolToMolFile(mol, dst)
    chg = Chem.GetFormalCharge(mol)
    print("%s -> %s  净电荷 %+d  重原子 %d  总原子 %d"
          % (src, dst, chg, mol.GetNumHeavyAtoms(), mol.GetNumAtoms()))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_complex.py —— 把蛋白 gro、去质子化配体、催化 Zn2+ 合成一个复合物

为什么不用 gmx insert-molecules：那样会随机撒配体，丢掉 2AW1 的晶体位姿。
这里直接按晶体坐标拼接，保证起始结构就是实验共晶的化学形态。

顺序：蛋白（4050 原子）→ COX（35 原子，净电荷 -1）→ ZN（1 原子，+2）
三者坐标同处 2AW1 的晶体坐标系，只做 Å→nm 换算。

同时：
  - 在 topol.top 的 [ system ] 前插入 COX_GMX.itp 的 include
  - 在 [ molecules ] 追加 COX 1 与 ZN 1
  - 写出 n_solute.txt，供后续生成 index.ndx 使用
"""
import os
import re
import sys


def read_gro(path):
    lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
    n = int(lines[1])
    atoms = lines[2:2 + n]
    box = lines[2 + n]
    if len(atoms) != n:
        sys.exit("gro 原子数不符：声明 %d，实读 %d" % (n, len(atoms)))
    return atoms, box


def read_mol2_atoms(path):
    out, inatom = [], False
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("@<TRIPOS>ATOM"):
            inatom = True
            continue
        if line.startswith("@<TRIPOS>"):
            if inatom:
                break
            continue
        if inatom and line.strip():
            f = line.split()
            out.append((f[1], float(f[2]), float(f[3]), float(f[4])))
    return out


def itp_atom_names(path):
    """取 COX_GMX.itp 中 [ atoms ] 段的原子名顺序，用于核对坐标与拓扑一致。"""
    names, inatom = [], False
    for line in open(path, encoding="utf-8", errors="replace"):
        s = line.strip()
        if s.startswith("["):
            inatom = (s.replace(" ", "") == "[atoms]")
            continue
        if inatom and s and not s.startswith(";"):
            names.append(s.split()[4])
    return names


def main():
    prot_gro, mol2, lig_itp = sys.argv[1], sys.argv[2], sys.argv[3]
    zn_pdb = sys.argv[4]
    out_gro = sys.argv[5]
    top = sys.argv[6]

    atoms, box = read_gro(prot_gro)
    lig = read_mol2_atoms(mol2)
    names = itp_atom_names(lig_itp)
    if len(lig) != len(names):
        sys.exit("配体原子数 %d 与 itp 中 %d 不一致" % (len(lig), len(names)))
    for i, (nm, _, _, _) in enumerate(lig):
        if nm != names[i]:
            sys.exit("第 %d 个原子名不一致：mol2 %s / itp %s" % (i + 1, nm, names[i]))

    zn = None
    for line in open(zn_pdb, encoding="utf-8", errors="replace"):
        if line.startswith("HETATM") and line[17:20].strip().upper() in ("ZN", "ZN2"):
            zn = tuple(float(line[30 + 8 * i:38 + 8 * i]) for i in range(3))
            break
    if zn is None:
        sys.exit("未在 %s 中找到 Zn" % zn_pdb)

    n_prot = len(atoms)
    n_lig = len(lig)
    n_tot = n_prot + n_lig + 1

    # 蛋白行原样保留（已是 nm）；配体与 Zn 由 Å 换算
    body = list(atoms)
    ri = 258
    for k, (nm, x, y, z) in enumerate(lig, start=1):
        body.append("%5d%-5s%5s%5d%8.3f%8.3f%8.3f"
                    % (n_prot + k, "COX", nm, ri, x / 10.0, y / 10.0, z / 10.0))
    body.append("%5d%-5s%5s%5d%8.3f%8.3f%8.3f"
                % (n_tot, "ZN", "ZN", ri + 1, zn[0] / 10.0, zn[1] / 10.0, zn[2] / 10.0))

    with open(out_gro, "w", encoding="utf-8") as fh:
        fh.write("2AW1 Valdecoxib(anion)-CA2-Zn complex\n")
        fh.write("%d\n" % n_tot)
        fh.write("\n".join(body) + "\n")
        fh.write(box.rstrip() + "\n")

    # 拓扑：acpype 的 itp 里带 [ atomtypes ]，必须挪到 forcefield 之后单独 include，
    # 否则 grompp 报 "Invalid order for directive atomtypes"
    raw = open(lig_itp, encoding="utf-8", errors="replace").read().splitlines(True)
    at_head, at_body, k = [], [], 0
    while k < len(raw):
        if raw[k].strip().replace(" ", "") == "[atomtypes]":
            at_head.append(raw[k])
            k += 1
            while k < len(raw) and not raw[k].lstrip().startswith("["):
                at_head.append(raw[k])
                k += 1
            break
        at_body.append(raw[k])
        k += 1
    at_body.extend(raw[k:])
    open("cox_atomtypes.itp", "w", encoding="utf-8").writelines(at_head)
    open("cox_mol.itp", "w", encoding="utf-8").writelines(at_body)
    print("已拆分配体拓扑：atomtypes %d 行，其余 %d 行" % (len(at_head), len(at_body)))

    # 拓扑：插 include、改 molecules
    txt = open(top, encoding="utf-8", errors="replace").read()
    if "cox_mol.itp" not in txt:
        txt = txt.replace("[ system ]", '#include "cox_mol.itp"\n\n[ system ]', 1)
    if "cox_atomtypes.itp" not in txt:
        txt = txt.replace('#include "amber99sb-ildn.ff/forcefield.itp"',
                          '#include "amber99sb-ildn.ff/forcefield.itp"\n#include "cox_atomtypes.itp"', 1)
    txt = re.sub(r"(?m)^Protein_chain_A\s+1\s*$",
                 "Protein_chain_A     1\nCOX                 1\nZN                  1\n", txt, count=1)
    if not txt.endswith("\n"):
        txt += "\n"
    open(top, "w", encoding="utf-8").write(txt)

    open("n_solute.txt", "w").write("%d\n" % n_tot)
    print("蛋白 %d + 配体 %d + Zn 1 = %d 原子" % (n_prot, n_lig, n_tot))
    print("配体净电荷应读作 -1；写出 %s，并已改 %s" % (out_gro, top))


if __name__ == "__main__":
    main()

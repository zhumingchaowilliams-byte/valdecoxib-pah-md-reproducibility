#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""prep_protein_ca12.py —— 6QNL（人源 CA12）受体准备

1. 只保留 A 链蛋白原子与催化 Zn2+，丢弃 J92 配体、水与其余三条链
2. 三个配位组氨酸按**实测配位氮**指定质子化态（6QNL 与 2AW1 一致）：
     His94  NE2 2.068 A 配位 -> HID（氢在 ND1）
     His96  NE2 2.067 A 配位 -> HID
     His119 ND1 2.004 A 配位 -> HIE（氢在 NE2）
3. A 链缺失的侧链原子，从同晶体另一条链的同源残基按骨架叠合嫁接
   （6QNL 是四聚体，A 链 GLN165 缺 CG/CD/OE1/NE2，B/C/D 完整）
4. **严格保留原文件的残基内原子顺序**：pdb2gmx 按文件顺序与残基库比对，
   全局按原子名排序会导致 "atom N not found"。嫁接原子追加在该残基末尾。
5. 输出 protein.pdb（含 Zn）与 protein_nozn.pdb（pdb2gmx 用）
"""
import sys
import numpy as np

CHAIN = "A"
HID_RES = (94, 96)
HIE_RES = (119,)
BACKBONE = ("N", "CA", "C", "O")


def parse_chains(path):
    """{chain: [(resseq, icode, atomname, line, xyz)]} 保留文件顺序"""
    out = {}
    seen = set()
    for line in open(path, encoding="utf-8", errors="replace"):
        if not line.startswith("ATOM"):
            continue
        ch = line[21]
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        key = (ch, line[22:26], line[26], line[12:16].strip())
        if key in seen:
            continue
        seen.add(key)
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        out.setdefault(ch, []).append(
            (line[22:26].strip(), line[26], line[12:16].strip(), line, xyz))
    return out


def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    V, S, Wt = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(V @ Wt))
    R = V @ np.diag([1.0, 1.0, d]) @ Wt
    return R, Q.mean(0) - R @ P.mean(0)


def group_residues(atoms):
    """按出现顺序分组：[(resseq, icode, [atom tuples])]"""
    order, groups = [], {}
    for ri, ic, an, line, xyz in atoms:
        k = (ri, ic)
        if k not in groups:
            groups[k] = []
            order.append(k)
        groups[k].append((an, line, xyz))
    return order, groups


def main(src, out_all, out_nozn):
    chains = parse_chains(src)
    a_atoms = chains[CHAIN]
    order, groups = group_residues(a_atoms)
    print("A 链残基 %d，原子 %d" % (len(order), len(a_atoms)))

    # 各链同名残基的原子表
    ref_groups = {}
    for ch in "BCD":
        if ch not in chains:
            continue
        o, g = group_residues(chains[ch])
        for k in o:
            ref_groups.setdefault(k, []).append(g[k])

    grafted = {}
    for k in order:
        cur = {an for an, _, _ in groups[k]}
        best = None
        for ref in ref_groups.get(k, []):
            names = {an for an, _, _ in ref}
            if len(names) > len(cur) and (best is None or len(names) > len(best)):
                best = ref
        if best is None:
            continue
        missing = [(an, line, xyz) for an, line, xyz in best if an not in cur]
        if not missing:
            continue
        bmap = {an: xyz for an, _, xyz in best}
        amap = {an: xyz for an, _, xyz in groups[k]}
        common = [an for an in BACKBONE if an in amap and an in bmap]
        if len(common) < 3:
            continue
        R, T = kabsch(np.array([bmap[a] for a in common]),
                      np.array([amap[a] for a in common]))
        rms = float(np.sqrt((((np.array([bmap[a] for a in common]) @ R.T + T)
                             - np.array([amap[a] for a in common])) ** 2).sum(1).mean()))
        newatoms = []
        for an, line, xyz in missing:
            p = R @ xyz + T
            nl = (line[:21] + CHAIN + line[22:30] +
                  "%8.3f%8.3f%8.3f" % (p[0], p[1], p[2]) + line[54:])
            newatoms.append((an, nl, p))
        grafted[k] = newatoms
        print("  嫁接残基 %s：补 %s，骨架叠合 RMSD %.3f A"
              % (k[0], [a for a, _, _ in newatoms], rms))

    out = []
    for k in order:
        for an, line, _xyz in groups[k]:
            if line[17:20].strip().upper() in ("HIS", "HID", "HIE", "HIP"):
                ri = int(k[0])
                if ri in HID_RES:
                    line = line[:17] + "HID" + line[20:]
                elif ri in HIE_RES:
                    line = line[:17] + "HIE" + line[20:]
            out.append(line)
        for an, line, _xyz in grafted.get(k, []):
            out.append(line)

    zn = [l for l in open(src, encoding="utf-8", errors="replace")
          if l.startswith("HETATM") and l[17:20].strip().upper() in ("ZN", "ZN2")
          and l[21] == CHAIN]

    with open(out_all, "w", encoding="utf-8") as fh:
        fh.writelines(out)
        fh.writelines(zn)
        fh.write("END\n")
    with open(out_nozn, "w", encoding="utf-8") as fh:
        fh.writelines(out)
        fh.write("END\n")
    print("输出蛋白原子 %d，Zn %d" % (len(out), len(zn)))
    for z in zn:
        print("  Zn %.3f %.3f %.3f" % tuple(float(z[30 + 8 * i:38 + 8 * i]) for i in range(3)))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])

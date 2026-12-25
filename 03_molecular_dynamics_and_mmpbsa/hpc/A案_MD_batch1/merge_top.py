#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""merge_top.py —— 把蛋白（+配体）与 Zn 合进同一个 moleculetype

为什么必须合并（v7→v9b 的结论）
--------------------------------
GROMACS 的排除表按 moleculetype 存放，`[ intermolecular_interactions ]` 明确禁止
产生排除项（手册 Table 13）。只要 Zn 与配体、Zn 与 His 分属不同 moleculetype，
Zn(+2) 与 N1(-1.25)、NE2 的库仑就无屏蔽：v7 Zn–N1 被压到 1.81 Å，v8 换成
Zn–His 被压到 1.90 Å。只有合进同一 moleculetype，nrexcl=3 才能同时排除。

两种模式
--------
complex    蛋白 + 配体 + Zn -> COMPLEX
protein_zn 蛋白 + Zn -> PROTEIN_ZN，配体保持独立 moleculetype

配位角一律从 --gro 起始结构实测，避免手写角度与初始几何不一致。
"""
import argparse, math, os, re, sys

SEC_ATOM_COUNT = {
    "atoms": 1, "bonds": 2, "pairs": 2, "pairs_nb": 2,
    "angles": 3, "dihedrals": 4, "constraints": 2, "exclusions": 2,
    "position_restraints": 1,
}


def parse_sections(lines):
    items, cur = [], None
    for ln in lines:
        m = re.match(r"^\s*\[\s*([a-zA-Z_0-9]+)\s*\]", ln)
        if m:
            cur = [m.group(1).lower(), [ln]]
            items.append(("sec", cur[0], cur[1]))
        elif cur is not None:
            cur[1].append(ln)
        else:
            items.append(("raw", ln))
    return items


def last_data_index(sec):
    k = 0
    for i, ln in enumerate(sec):
        s = ln.strip()
        if s and not s.startswith((";", "#")):
            k = i
    return k


def max_atom(lines):
    n = 0
    for ln in lines:
        s = ln.strip()
        if s and not s.startswith((";", "#")):
            try:
                n = max(n, int(s.split()[0]))
            except ValueError:
                pass
    return n


def renumber(secname, lines, off):
    n = SEC_ATOM_COUNT.get(secname)
    if n is None:
        return lines
    out = []
    for ln in lines:
        s = ln.strip()
        if not s or s.startswith((";", "#")):
            out.append(ln)
            continue
        p = ln.split()
        if len(p) < n:
            out.append(ln)
            continue
        try:
            head = [str(int(p[i]) + off) for i in range(n)]
        except ValueError:
            out.append(ln)
            continue
        out.append("  " + "  ".join(head) + "  " + " ".join(p[n:]) + "\n")
    return out


def read_gro(path):
    lines = open(path).read().splitlines()
    n = int(lines[1])
    d = {}
    for l in lines[2:2 + n]:
        idx = int(l[15:20])
        d[idx] = (float(l[20:28]), float(l[28:36]), float(l[36:44]))
    return d


def angle(a, b, c):
    v1 = [a[i] - b[i] for i in range(3)]
    v2 = [c[i] - b[i] for i in range(3)]
    n1 = math.sqrt(sum(v * v for v in v1))
    n2 = math.sqrt(sum(v * v for v in v2))
    cs = sum(v1[i] * v2[i] for i in range(3)) / (n1 * n2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cs))))


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", required=True)
    ap.add_argument("--lig", required=True)
    ap.add_argument("--mode", choices=["complex", "protein_zn"], default="complex")
    ap.add_argument("--gro", required=True, help="装配好的 complex.gro（算配位角用）")
    ap.add_argument("--b0", type=float, default=None, help="Zn–N1 目标键长 nm")
    ap.add_argument("--n1", type=int, default=4, help="配体局部 N1 序号")
    ap.add_argument("--zn-partners", type=int, nargs=3, required=True)
    ap.add_argument("--zn-b0", type=float, nargs=3, required=True)
    ap.add_argument("--kb", type=float, default=250000.0)
    ap.add_argument("--kang", type=float, default=500.0)
    ap.add_argument("--out", default="topol_md.top")
    a = ap.parse_args()

    top = open(a.top).read().splitlines(True)
    i_mol = next(i for i, l in enumerate(top) if re.match(r"^\s*\[\s*moleculetype", l))
    i_sys = next(i for i, l in enumerate(top) if re.match(r"^\s*\[\s*system", l))
    preamble, molblk, tail = top[:i_mol], top[i_mol:i_sys], top[i_sys:]

    p_items = parse_sections(molblk)
    n_prot = 0
    for it in p_items:
        if it[0] == "sec" and it[1] == "atoms":
            n_prot = max_atom(it[2])

    # 配体 itp：拆出 [ atomtypes ]（必须放在 forcefield 之后、moleculetype 之前）
    lig_lines = open(a.lig).read().splitlines(True)
    at_block, rest, i = [], [], 0
    while i < len(lig_lines):
        if re.match(r"^\s*\[\s*atomtypes\s*\]", lig_lines[i], re.I):
            at_block.append(lig_lines[i])
            i += 1
            while i < len(lig_lines) and not re.match(r"^\s*\[", lig_lines[i]):
                at_block.append(lig_lines[i])
                i += 1
        else:
            rest.append(lig_lines[i])
            i += 1
    lig_items = parse_sections(rest)
    n_lig, lig_res = 0, None
    for it in lig_items:
        if it[0] == "sec" and it[1] == "atoms":
            n_lig = max_atom(it[2])
        if it[0] == "sec" and it[1] == "moleculetype":
            for l2 in it[2]:
                s2 = l2.split()
                if len(s2) >= 2 and not l2.strip().startswith((";", "[")):
                    lig_res = s2[0]
                    break
    merge_lig = (a.mode == "complex")
    off = n_prot
    n_total = n_prot + n_lig + 1
    # Zn 在 moleculetype 内必须是局部编号：并入配体时排在配体之后，否则紧接蛋白
    zn = n_total if merge_lig else n_prot + 1
    print("蛋白 %d，配体 %d（%s），Zn 段内编号 %d（全局 %d），模式 %s"
          % (n_prot, n_lig, lig_res, zn, n_total, a.mode))

    g = read_gro(a.gro)
    if len(g) != n_total:
        sys.exit("gro 原子数 %d 与拓扑 %d 不一致" % (len(g), n_total))
    zpos = g[n_total]
    n1 = off + a.n1
    if merge_lig:
        print("起始结构 Zn–N1 = %.3f nm（目标 b0 = %.4f nm）" % (dist(g[n1], zpos), a.b0))
    for p, b in zip(a.zn_partners, a.zn_b0):
        print("起始结构 Zn–His(%d) = %.3f nm（目标 b0 = %.4f nm）"
              % (p, dist(g[p], zpos), b))

    # 配体段并入
    if merge_lig:
        added = {}
        for it in lig_items:
            if it[0] != "sec" or it[1] == "moleculetype":
                continue
            name, lines = it[1], it[2]
            data = renumber(name, lines[1:], off)
            target = None
            for pit in p_items:
                if pit[0] == "sec" and pit[1] == name:
                    target = pit
            if target is None:
                p_items.append(("sec", name, ["[ %s ]\n" % name] + data))
            else:
                k = last_data_index(target[2])
                target[2][k + 1:k + 1] = data
            added[name] = added.get(name, 0) + len(
                [1 for l in data if l.strip() and not l.strip().startswith((";", "#"))])
        print("并入配体各段：", added)

    zn_atom = ("%6d   %-5s%3d   %-4s %-5s%4d%12.6f%13.5f ; qtot 2.000\n"
               % (zn, "Zn", 1, "ZN", "ZN", 1, 2.0, 65.4))
    for it in p_items:
        if it[0] == "sec" and it[1] == "atoms":
            k = last_data_index(it[2])
            it[2][k + 1:k + 1] = ["\n; 催化 Zn2+\n", zn_atom]

    blines = ["\n; Zn 配位键（段内 funct 1，nrexcl=3 自动排除 1-2/1-3）\n"]
    if merge_lig:
        blines.append("%6d %6d   1    %.5e    %.4e ; Zn - N1\n" % (zn, n1, a.b0, a.kb))
    for p, b in zip(a.zn_partners, a.zn_b0):
        blines.append("%6d %6d   1    %.5e    %.4e ; Zn - His\n" % (zn, p, b, a.kb))
    for it in p_items:
        if it[0] == "sec" and it[1] == "bonds":
            k = last_data_index(it[2])
            it[2][k + 1:k + 1] = blines

    alines = ["\n; Zn 配位角（th0 取自起始结构实测）\n"]
    if merge_lig:
        for p in a.zn_partners:
            alines.append("%6d %6d %6d   1    %.3f    %.1f ; N1-Zn-His\n"
                          % (n1, zn, p, angle(g[n1], zpos, g[p]), a.kang))
    P = a.zn_partners
    for i in range(3):
        for j in range(i + 1, 3):
            alines.append("%6d %6d %6d   1    %.3f    %.1f ; His-Zn-His\n"
                          % (P[i], zn, P[j], angle(g[P[i]], zpos, g[P[j]]), a.kang))
    for it in p_items:
        if it[0] == "sec" and it[1] == "angles":
            k = last_data_index(it[2])
            it[2][k + 1:k + 1] = alines

    newname = "COMPLEX" if merge_lig else "PROTEIN_ZN"
    new_mol = []
    for it in p_items:
        if it[0] == "raw":
            new_mol.append(it[1])
        elif it[1] == "moleculetype":
            for ln in it[2]:
                s = ln.strip()
                if s and not s.startswith((";", "[")):
                    new_mol.append(re.sub(r"^(\s*)\S+(\s+)3\s*$", r"\1" + newname + r"\2 3", ln))
                else:
                    new_mol.append(ln)
        else:
            new_mol.extend(it[2])

    drop = re.compile(r'cox_mol\.itp|COX_GMX\.itp|ETO_GMX\.itp|cox_zn\.itp|zn_restraint')
    preamble = [l for l in preamble if not drop.search(l)]
    new_mol = [l for l in new_mol if not drop.search(l)]

    # 插入配体 atomtypes（紧跟 forcefield.itp）
    if at_block:
        ins = None
        for idx, l in enumerate(preamble):
            if "forcefield.itp" in l:
                ins = idx + 1
        if ins is None:
            sys.exit("preamble 里找不到 forcefield.itp")
        preamble = preamble[:ins] + ["\n; 配体 GAFF 原子类型\n"] + at_block + preamble[ins:]

    # protein_zn 模式：配体保持独立 moleculetype，需 include（放在 [ system ] 之前）
    # 注意不能直接 include 原 itp——它自带 [ atomtypes ]，重复定义会与已上移的块冲突，
    # 故写一份剥掉 atomtypes 的净化副本再 include。
    if not merge_lig:
        clean = os.path.join(os.path.dirname(os.path.abspath(a.out)),
                             "lig_%s.itp" % (lig_res or "LIG"))
        with open(clean, "w", encoding="utf-8") as fh:
            fh.write("; 配体分子（atomtypes 已上移至 forcefield.itp 之后）\n")
            for it in lig_items:
                if it[0] == "raw":
                    fh.write(it[1])
                else:
                    fh.writelines(it[2])
        print("配体净化 itp：%s" % clean)
        new_mol = new_mol + ['\n#include "%s"\n' % os.path.basename(clean)]

    # [molecules]
    mol_out, done = [], False
    for ln in tail:
        s = ln.split()
        if len(s) >= 2 and s[0] in ("Protein_chain_A", "COX", "ETO", "ZN",
                                    "COMPLEX", "PROTEIN_ZN"):
            if not done:
                mol_out.append("%s 1\n" % newname)
                if not merge_lig:
                    mol_out.append("%s 1\n" % lig_res)
                done = True
            continue
        mol_out.append(ln)

    out = "".join(preamble) + "".join(new_mol) + "".join(mol_out)
    open(a.out, "w").write(out)
    print("已写出 %s" % a.out)
    idx = out.find("[ molecules ]")
    print(out[idx:idx + 200])


if __name__ == "__main__":
    main()

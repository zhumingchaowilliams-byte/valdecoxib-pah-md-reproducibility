#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_complex2.py —— 蛋白 gro + 配体 gro（acpype）+ 催化 Zn 拼成复合物

顺序必须与拓扑一致：蛋白 → 配体 → Zn。
配体与蛋白同在靶点晶体坐标系（acpype 由叠合后的 sdf 生成，未做平移），
只需统一残基名与原子编号。
"""
import sys


def read_gro(path):
    lines = open(path).read().splitlines()
    n = int(lines[1])
    atoms = lines[2:2 + n]
    box = lines[2 + n]
    if len(atoms) != n:
        sys.exit("%s 原子数不符" % path)
    return atoms, box


def main():
    prot_gro, lig_gro, lig_res, zn_pdb, out_gro = sys.argv[1:6]
    mode = sys.argv[6] if len(sys.argv) > 6 else "complex"
    patoms, box = read_gro(prot_gro)
    latoms, _ = read_gro(lig_gro)

    zn = None
    for line in open(zn_pdb, encoding="utf-8", errors="replace"):
        if line.startswith("HETATM") and line[17:20].strip().upper() in ("ZN", "ZN2"):
            zn = tuple(float(line[30 + 8 * i:38 + 8 * i]) for i in range(3))
            break
    if zn is None:
        sys.exit("未找到 Zn")

    n_prot = len(patoms)
    n_lig = len(latoms)
    n_tot = n_prot + n_lig + 1
    lig_ri = 901

    def zn_at(atomnr):
        return ("%5d%-5s%5s%5d%8.3f%8.3f%8.3f"
                % (lig_ri + 1, "ZN", "ZN", atomnr, zn[0] / 10, zn[1] / 10, zn[2] / 10))

    # 顺序必须与 [ molecules ] 一致：
    #   complex    蛋白 -> 配体 -> Zn（单一 COMPLEX）
    #   protein_zn 蛋白 -> Zn -> 配体（PROTEIN_ZN 与 ETO 两个 moleculetype）
    body = list(patoms)
    if mode == "protein_zn":
        body.append(zn_at(n_prot + 1))
        for k, l in enumerate(latoms, start=1):
            x, y, z = l[20:28], l[28:36], l[36:44]
            body.append("%5d%-5s%5s%5d%8s%8s%8s"
                        % (lig_ri, lig_res[:5], l[10:15].strip()[:5], n_prot + 1 + k, x, y, z))
    else:
        for k, l in enumerate(latoms, start=1):
            x, y, z = l[20:28], l[28:36], l[36:44]
            body.append("%5d%-5s%5s%5d%8s%8s%8s"
                        % (lig_ri, lig_res[:5], l[10:15].strip()[:5], n_prot + k, x, y, z))
        body.append(zn_at(n_tot))

    with open(out_gro, "w", encoding="utf-8") as fh:
        fh.write("CA12 complex: protein + %s + Zn (%s)\n" % (lig_res, mode))
        fh.write("%d\n" % n_tot)
        fh.write("\n".join(body) + "\n")
        fh.write(box.rstrip() + "\n")
    print("蛋白 %d + 配体 %d + Zn 1 = %d 原子，顺序 %s" % (n_prot, n_lig, n_tot, mode))


if __name__ == "__main__":
    main()

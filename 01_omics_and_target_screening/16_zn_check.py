#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""16_zn_check.py —— 碳酸酐酶重对接的 Zn2+ 配位几何校验

判据（朱老师 2026-12-07 定）：
  重对接除 RMSD <= 2.0 Å 外，磺酰胺 N 与催化 Zn2+ 的距离须落在 1.8–2.4 Å。

做法：
  1. 从受体 PDBQT 取 Zn（AD4 类型 Zn）坐标
  2. 从晶体配体 PDB 取全部 N 原子，报告最近者（作基准）
  3. 从重对接位姿（MODEL 1）取全部 N 原子，报告最近者
  4. 不假定原子名与顺序，逐一列出每个 N 到 Zn 的距离，避免映射错误导致的假通过

用法： python 16_zn_check.py <docking_dir>
输出： validation_dock/zn_coordination.tsv
"""
import os
import sys

METAL = ("ZN", "ZN2")


def parse_zn(pdbqt):
    out = []
    with open(pdbqt, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            res = line[17:20].strip().upper()
            typ = line[77:79].strip() if len(line) > 77 else ""
            if res in METAL or typ.lower() in ("zn",):
                out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        if not out:   # 有些构建把金属写成 HETATM ZN 但类型列为空
            fh2 = open(pdbqt, encoding="utf-8", errors="replace")
            for line in fh2:
                if line.startswith("HETATM") and line[17:20].strip().upper() in METAL:
                    out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            fh2.close()
    return out


def parse_n_pdb(path):
    """晶体配体：按元素列判定 N。"""
    out = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            name = line[12:16].strip()
            el = (line[76:78].strip() if len(line) > 76 else "") or name[:1]
            if el.upper() == "N":
                out.append((name, float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return out


def parse_n_pdbqt_model1(path):
    """重对接位姿：只取 MODEL 1，按 PDBQT 原子类型判定 N。"""
    out, inmodel = [], False
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("MODEL"):
                if inmodel:
                    break
                inmodel = True
                continue
            if line.startswith("ENDMDL"):
                break
            if not line.startswith(("ATOM", "HETATM")):
                continue
            typ = line[77:79].strip() if len(line) > 77 else ""
            if typ.upper() in ("N", "NA", "NS"):
                out.append((typ, float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return out


def dist(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


def main():
    d = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else ".")
    vd = os.path.join(d, "validation_dock")
    rows = []
    for gene in ("CA12", "CA2", "CA4"):
        rec = None
        for cand in os.listdir(d):
            if cand.startswith(gene + "_") and cand.endswith(".pdbqt"):
                rec = os.path.join(d, cand)
                break
        pose = os.path.join(vd, "%s_out.pdbqt" % gene)
        nat_dir = os.path.join(d, "native_ligands")
        nat = None
        if os.path.isdir(nat_dir):
            cand = [f for f in os.listdir(nat_dir) if f.startswith(gene + "_") and f.endswith("_crystal.pdb")]
            if cand:
                nat = os.path.join(nat_dir, cand[0])
        if not rec or not os.path.exists(pose):
            rows.append((gene, "", "", "缺文件", "", "", ""))
            continue
        zns = parse_zn(rec)
        if not zns:
            rows.append((gene, "", "", "受体无Zn", "", "", ""))
            continue
        zn = zns[0]
        # 晶体基准
        nat_best = ("", float("nan"))
        if nat and os.path.exists(nat):
            ns = parse_n_pdb(nat)
            ds = sorted(((dist((x, y, z), zn), nm) for nm, x, y, z in ns))
            if ds:
                nat_best = (ds[0][1], ds[0][0])
        ps = parse_n_pdbqt_model1(pose)
        ds = sorted(((dist((x, y, z), zn), t) for t, x, y, z in ps))
        if ds:
            pose_best = (ds[0][1], ds[0][0])
        else:
            pose_best = ("", float("nan"))
        ok = 1.8 <= pose_best[1] <= 2.4
        rows.append((gene, "%.3f" % nat_best[1], "%.3f" % pose_best[1],
                     "PASS" if ok else "FAIL", nat_best[0], pose_best[0],
                     "; ".join("%.2f" % v for v, _ in ds[:4])))
        print(f"{gene}: 晶体 N–Zn {nat_best[1]:.3f} Å；重对接 {pose_best[1]:.3f} Å → "
              f"{'PASS' if ok else 'FAIL'}（最近 N 原子类型 {pose_best[0]}）")
        print(f"    位姿内全部 N–Zn 距离：{', '.join('%.2f' % v for v, _ in ds)}")

    out = os.path.join(vd, "zn_coordination.tsv")
    with open(out, "w", encoding="utf-8", newline="") as fh:
        fh.write("gene\tzn_n_distance_crystal_A\tzn_n_distance_pose_A\tstatus\tcrystal_n_atom\tpose_n_type\tall_n_distances\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"\n写出 {out}")


if __name__ == "__main__":
    main()

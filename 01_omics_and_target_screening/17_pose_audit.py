#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""17_pose_audit.py —— 逐位姿审计：9 个位姿各自的 Vina 分数、RMSD 与 Zn–N 距离

用途：判断 CA2/CA12 重对接失败是"采样不足"还是"打分排序错误"。
若位姿库中存在同时满足 RMSD<=2.0 与 N–Zn 1.8–2.4 的位姿，但未被排在第一位，
则问题是打分函数缺少金属配位项，而不是盒或受体有错。

用法： python 17_pose_audit.py <docking_dir>
输出： validation_dock/pose_audit.tsv
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rmsd as R


def split_models(path, outdir, gene):
    """把多模型 pdbqt 拆成单模型文件，返回 [(model_no, score, tmpfile)]。"""
    models, cur, score, no = [], [], None, 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("MODEL"):
                cur, score, no = [], None, no + 1
                continue
            if line.startswith("REMARK VINA RESULT"):
                parts = line.split()
                try:
                    score = float(parts[3])
                except (IndexError, ValueError):
                    score = None
                continue
            if line.startswith("ENDMDL"):
                if cur:
                    models.append((no, score, cur))
                cur = []
                continue
            if line.startswith(("ATOM", "HETATM")):
                cur.append(line)
    if cur:
        models.append((no, score, cur))
    out = []
    for no, sc, lines in models:
        p = os.path.join(outdir, "%s_model%d.pdbqt" % (gene, no))
        with open(p, "w", encoding="utf-8") as fh:
            fh.writelines(lines)
            fh.write("END\n")
        out.append((no, sc, p))
    return out


def n_dist(pose_path, zn):
    best = None
    with open(pose_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            typ = line[77:79].strip().upper() if len(line) > 77 else ""
            if typ not in ("N", "NA", "NS"):
                continue
            p = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            d = sum((a - b) ** 2 for a, b in zip(p, zn)) ** 0.5
            if best is None or d < best:
                best = d
    return best


def main():
    d = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else ".")
    vd = os.path.join(d, "validation_dock")
    nat = os.path.join(d, "native_ligands")
    rows = []
    for gene in ("CA12", "CA2", "CA4"):
        rec = None
        for f in os.listdir(d):
            if f.startswith(gene + "_") and f.endswith(".pdbqt"):
                rec = os.path.join(d, f)
                break
        zns = R.read_heavy_atoms  # 占位，避免未用告警
        zn = None
        with open(rec, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("HETATM") and line[17:20].strip().upper() in ("ZN", "ZN2"):
                    zn = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                    break
        prep = [os.path.join(nat, f) for f in os.listdir(nat)
                if f.startswith(gene + "_") and f.endswith(".pdbqt")][0]
        crys = [os.path.join(nat, f) for f in os.listdir(nat)
                if f.startswith(gene + "_") and f.endswith("_crystal.pdb")][0]
        for no, sc, p in split_models(os.path.join(vd, "%s_out.pdbqt" % gene), vd, gene):
            try:
                r = R.identity_rmsd(crys, prep, p)[0]
            except Exception as e:
                r = float("nan")
            dz = n_dist(p, zn) if zn else float("nan")
            ok = (r <= 2.0) and (1.8 <= dz <= 2.4)
            rows.append((gene, no, "" if sc is None else "%.3f" % sc,
                         "%.3f" % r, "%.3f" % dz, "PASS" if ok else "FAIL"))
    out = os.path.join(vd, "pose_audit.tsv")
    with open(out, "w", encoding="utf-8", newline="") as fh:
        fh.write("gene\tmodel\tvina_kcal_per_mol\trmsd_A\tzn_n_A\tdual_criterion\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("gene  model  vina      RMSD    N-Zn    dual")
    for r in rows:
        print("%-6s %-6s %-9s %-7s %-7s %s" % r)
    print("\n写出 %s" % out)


if __name__ == "__main__":
    main()

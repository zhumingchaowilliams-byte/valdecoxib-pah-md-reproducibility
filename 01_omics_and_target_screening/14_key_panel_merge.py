#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""14_key_panel_merge.py —— 把低氧、疾病、空间、单细胞四层结果合成一张靶点决策表

输入（均在 results/）：
  target_availability.tsv  08 产出，低氧合并 Z/P + 人 PAH DEG + WGCNA 模块
  spatial_key_panel.tsv    10 产出，5 个对比的 logFC 与 adjP
  sc_key_panel.tsv         13 产出，细胞类型检出率 + 各细胞类型 PAH vs Donor 的 logFC/adjP

输出：
  target_three_layer_panel.tsv   一基因一行，便于拍板
  （终端同时打印 Markdown 表）
"""
import csv, os, sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(BASE, "results")

def rd(fn):
    p = fn if os.path.isabs(fn) else os.path.join(BASE, fn)
    p = p if os.path.exists(p) else os.path.join(R, fn)
    if not os.path.exists(p):
        sys.exit(f"缺少 {p}")
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def num(x, d=None):
    try:
        if x in ("", "NA", None):
            return d
        return float(x)
    except ValueError:
        return d

av = {r["gene"]: r for r in rd("target_availability.tsv")}
sp = {r["gene"]: r for r in rd("spatial_key_panel.tsv")}
sc = {r["gene"]: r for r in rd("sc_key_panel.tsv")}

CA = ["CA1","CA2","CA3","CA4","CA5A","CA5B","CA6","CA7","CA9","CA12","CA13","CA14"]
PTGS = ["PTGS1","PTGS2","PTGDS","PTGES","PTGES2","PTGIS","PTGFR","TBXA2R","TBXAS1","HPGDS","PLA2G4A"]
PRIMARY = {r["gene"] for r in rd("genesets/targets_primary_genes.tsv")}
if not PRIMARY:
    PRIMARY = {"PTGS2","PTGS1","CA12","CA9","CA2","ALOX15","CA5B","CA6","CA13","CA14",
               "MT-CO2","CA4","PTGES","MAPK14","HDAC6","ADRA2B","CA5A","TSHR","CYP2D6"}

genes = [g for g in (CA + PTGS) if g in av or g in sp or g in sc]
SP_CON = ["IM","ADV","LESvsADV","LESvsIM","OBLvsIM"]
SC_CT = ["SMC 1","SMC 2","Endo 1","Mono / Macs","T cells","DC","NK cells"]

rows = []
for g in genes:
    a, s, c = av.get(g, {}), sp.get(g, {}), sc.get(g, {})
    # 空间：取 |logFC| 最大的对比
    best_c, best_lfc, best_p = "", None, None
    for k in SP_CON:
        v = num(s.get(f"{k}_logFC"))
        if v is not None and (best_lfc is None or abs(v) > abs(best_lfc)):
            best_c, best_lfc, best_p = k, v, num(s.get(f"{k}_adjP"))
    # 单细胞：检出率最高的细胞类型
    pcts = {k: num(c.get(f"{k}_pct")) for k in SC_CT + ["Fibro","B cells","Epithelial","Granulocytes","Mast cells"]}
    pcts = {k: v for k, v in pcts.items() if v is not None}
    top_ct, top_pct = (max(pcts.items(), key=lambda kv: kv[1]) if pcts else ("", None))
    # 单细胞：血管相关细胞类型里的最大 |logFC|
    vasc = {k: num(c.get(f"{k}_logFC")) for k in ("SMC 1","SMC 2","Endo 1")}
    vasc = {k: v for k, v in vasc.items() if v is not None}
    v_ct, v_lfc, v_p = ("", None, None)
    if vasc:
        v_ct = max(vasc, key=lambda k: abs(vasc[k])); v_lfc = vasc[v_ct]; v_p = num(c.get(f"{v_ct}_adjP"))

    rows.append(dict(
        gene=g, in_primary="是" if g in PRIMARY else "否",
        best_nM=a.get("best_nM", s.get("best_nM", "")), n_valid=a.get("n_valid", c.get("n_valid", "")),
        compounds=a.get("compounds", c.get("compounds", "")),
        hyp_Z=a.get("Z_hyp", ""), hyp_P=a.get("P_hyp", ""), hyp_call=a.get("hypoxia_call", "未纳入低氧层"),
        dis_logFC=a.get("logFC_pah", ""), dis_adjP=a.get("adjP_pah", ""), module=a.get("module", ""),
        sp_best=best_c, sp_logFC="" if best_lfc is None else f"{best_lfc:.2f}",
        sp_adjP="" if best_p is None else f"{best_p:.3g}",
        sp_found="是" if s else "面板未检出",
        sc_top=top_ct, sc_pct="" if top_pct is None else f"{top_pct:.0f}",
        sc_vasc=v_ct, sc_logFC="" if v_lfc is None else f"{v_lfc:.2f}",
        sc_adjP="" if v_p is None else f"{v_p:.3g}",
    ))

out = os.path.join(R, "target_three_layer_panel.tsv")
with open(out, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)
print(f"写出 {out}（{len(rows)} 行）\n")

# 终端 Markdown
hdr = ["基因","主集","最优 nM","低氧 Z (P)","低氧判定","PAH logFC (adjP)","模块",
       "空间最显著对比","空间 logFC (adjP)","单细胞最高检出","血管壁 logFC"]
print("| " + " | ".join(hdr) + " |")
print("|" + "|".join(["---"] * len(hdr)) + "|")
for r in rows:
    print("| " + " | ".join([
        r["gene"], r["in_primary"], r["best_nM"],
        f'{num(r["hyp_Z"], float("nan")):.2f} ({num(r["hyp_P"], float("nan")):.3f})' if r["hyp_Z"] not in ("", "NA") else "—",
        r["hyp_call"],
        f'{num(r["dis_logFC"], float("nan")):+.2f} ({num(r["dis_adjP"], float("nan")):.3g})' if r["dis_logFC"] not in ("", "NA") else "—",
        r["module"] or "—",
        (f'{r["sp_best"]}' if r["sp_found"] == "是" else "未检出"),
        (f'{num(r["sp_logFC"]):+.2f} ({r["sp_adjP"]})' if r["sp_found"] == "是" else "—"),
        (f'{r["sc_top"]} {r["sc_pct"]}%' if r["sc_top"] else "—"),
        (f'{r["sc_vasc"]} {r["sc_logFC"]} ({r["sc_adjP"]})' if r["sc_vasc"] else "—"),
    ]) + " |")

#!/usr/bin/env python3
# 01_fetch_targets.py (v2, 2026-12-07)
# 修正：①强制 standard_relation ∈ {"=","<","<="}，剔除 ">" 类脱靶阴性记录；
#       ②剔除 data_validity_comment 非空记录；
#       ③同时输出 best_nM 与 median_nM 及有效条数 n_valid，便于识别单条异常值；
#       ④按 ≤1000 nM（亚微摩尔主集）/ 1000–10000 nM / >10000 nM 分层；
#       ⑤只保留 人源 SINGLE PROTEIN 且有基因符号者。
# 输出： genesets/coxib_class_targets.tsv, genesets/valdecoxib_targets.tsv,
#        genesets/targets_primary_genes.tsv, genesets/targets_extended_genes.tsv
import json, urllib.request, time, os, csv, statistics
from collections import defaultdict

BASE = "https://www.ebi.ac.uk/chembl/api/data"
OUT = os.path.expanduser("~/haph_nettox/genesets")
os.makedirs(OUT, exist_ok=True)

COMPOUNDS = [("Valdecoxib", "CHEMBL865"),
             ("Celecoxib", "CHEMBL118"),
             ("Etoricoxib", "CHEMBL416146")]

VALID_REL = {"=", "<", "<="}
VALID_TYPE = ("IC50", "Ki", "EC50", "Kd", "AC50", "Potency")

def get(url, tries=4):
    last = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return json.load(r)
        except Exception as e:
            last = e
            time.sleep(3 * (i + 1))
    raise RuntimeError(f"GET failed {url}: {last}")

def all_activities(mol):
    out, off = [], 0
    while True:
        d = get(f"{BASE}/activity.json?molecule_chembl_id={mol}&limit=1000&offset={off}")
        out += d["activities"]
        if not d.get("page_meta", {}).get("next"):
            break
        off += 1000
        if off > 20000:
            break
    return out

def targets_by_ids(ids):
    res = {}
    ids = list(ids)
    for i in range(0, len(ids), 40):
        q = ",".join(ids[i:i+40])
        d = get(f"{BASE}/target.json?target_chembl_id__in={q}&limit=1000")
        for t in d["targets"]:
            gene, acc = None, None
            for c in (t.get("target_components") or []):
                for s in (c.get("target_component_synonyms") or []):
                    if s.get("syn_type") == "GENE_SYMBOL":
                        gene = s.get("component_synonym"); break
                acc = acc or c.get("accession")
                if gene: break
            res[t["target_chembl_id"]] = dict(
                pref=t.get("pref_name"), organism=t.get("organism"),
                type=t.get("target_type"), gene=gene, acc=acc)
        time.sleep(0.3)
    return res

def to_nM(v, u):
    try:
        v = float(v)
    except Exception:
        return None
    if u == "nM":  return v
    if u == "uM":  return v * 1e3
    if u == "mM":  return v * 1e6
    if u == "pM":  return v / 1e3
    if u == "M":   return v * 1e9
    if u == "fM":  return v / 1e6
    return None

def valid_potency(a):
    """返回 (nM, type, relation)；不合格返回 (None, None, None)"""
    if a.get("data_validity_comment"):          return None, None, None
    rel = a.get("standard_relation")
    if rel not in VALID_REL:                     return None, None, None
    if a.get("standard_type") not in VALID_TYPE: return None, None, None
    v = to_nM(a.get("standard_value"), a.get("standard_units"))
    if v is None or v <= 0:                      return None, None, None
    return v, a.get("standard_type"), rel

rows, summary = [], []
for name, mol in COMPOUNDS:
    acts = all_activities(mol)
    per = defaultdict(lambda: dict(n_all=0, vals=[], types=[], n_eq=0, n_lt=0))
    for a in acts:
        tid = a.get("target_chembl_id")
        if not tid: continue
        rec = per[tid]; rec["n_all"] += 1
        val, typ, rel = valid_potency(a)
        if val is not None:
            rec["vals"].append(val); rec["types"].append(typ)
            if rel == "=": rec["n_eq"] += 1
            else:          rec["n_lt"] += 1
    tinfo = targets_by_ids(per.keys())
    n_valid_t = n_human = n_single = 0
    for tid, rec in per.items():
        if not rec["vals"]:            # 无任何有效活性 → 不是靶点
            continue
        n_valid_t += 1
        ti = tinfo.get(tid, {})
        org = ti.get("organism") or ""
        ttype = ti.get("type") or ""
        gene = ti.get("gene") or ""
        if org == "Homo sapiens": n_human += 1
        if not (org == "Homo sapiens" and ttype == "SINGLE PROTEIN" and gene):
            continue
        n_single += 1
        vals = rec["vals"]
        best = min(vals)
        rows.append(dict(
            compound=name, chembl_mol=mol, target_chembl_id=tid, gene=gene,
            uniprot=(ti.get("acc") or ""), target_name=(ti.get("pref") or ""),
            organism=org, target_type=ttype,
            n_act_all=rec["n_all"], n_valid=len(vals),
            n_eq=rec["n_eq"], n_lt=rec["n_lt"],
            best_nM=round(best, 3), best_type=rec["types"][vals.index(best)],
            median_nM=round(statistics.median(vals), 3)))
    summary.append((name, mol, len(acts), len(per), n_valid_t, n_human, n_single))
    print(f"{name}: activities={len(acts)} targets_raw={len(per)} targets_valid={n_valid_t} "
          f"human={n_human} human_single_with_gene={n_single}", flush=True)

def tier(x):
    if x <= 1000:  return "<=1000"
    if x <= 10000: return "1000-10000"
    return ">10000"
for r in rows:
    r["affinity_tier"] = tier(r["best_nM"])

allf = os.path.join(OUT, "coxib_class_targets.tsv")
cols = ["compound","chembl_mol","target_chembl_id","gene","uniprot","target_name",
        "organism","target_type","n_act_all","n_valid","n_eq","n_lt",
        "best_nM","best_type","median_nM","affinity_tier"]
with open(allf, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows)

v = [r for r in rows if r["compound"] == "Valdecoxib"]
with open(os.path.join(OUT, "valdecoxib_targets.tsv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(v)

# 逐基因聚合，供下游动态取用
best_by_gene = {}
for r in rows:
    g = r["gene"]; b = r["best_nM"]
    if g not in best_by_gene or b < best_by_gene[g]["best_nM"]:
        best_by_gene[g] = r
prim = [dict(gene=g, best_nM=d["best_nM"], median_nM=d["median_nM"], n_valid=d["n_valid"],
             compounds=d["compound"], best_type=d["best_type"])
        for g, d in best_by_gene.items() if d["best_nM"] <= 1000]
ext = [dict(gene=g, best_nM=d["best_nM"], median_nM=d["median_nM"], n_valid=d["n_valid"],
            compounds=d["compound"], best_type=d["best_type"])
       for g, d in best_by_gene.items() if d["best_nM"] <= 10000]
for fn, data in (("targets_primary_genes.tsv", prim), ("targets_extended_genes.tsv", ext)):
    with open(os.path.join(OUT, fn), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["gene","best_nM","median_nM","n_valid","compounds","best_type"],
                           delimiter="\t"); w.writeheader(); w.writerows(sorted(data, key=lambda x: x["best_nM"]))

print("\n=== 汇总 ===")
for s in summary:
    print(f"{s[0]}\tactivities={s[2]}\ttargets_raw={s[3]}\ttargets_valid={s[4]}\thuman={s[5]}\thuman_single_gene={s[6]}")

import collections
c = collections.Counter(r["affinity_tier"] for r in rows)
print("\n记录级亲和力分层:", dict(c))
print("唯一基因:", len(best_by_gene), " 主集(<=1000nM):", len(prim), " 扩展集(<=10000nM):", len(ext))

print("\n=== 单条异常值排查（指定基因）===")
for g in ["PTGS1","PTGS2","LMNA","CA2","CA4","CA9","CA12","CA5B","PDE5A","MAPK14","ADRA1A"]:
    hit = [r for r in rows if r["gene"] == g]
    if not hit:
        print(f"{g}\t无记录"); continue
    for r in hit:
        print(f"{r['gene']}\t{r['compound']}\tn_all={r['n_act_all']}\tn_valid={r['n_valid']}"
              f"\tbest={r['best_nM']}\tmedian={r['median_nM']}\t{r['best_type']}")

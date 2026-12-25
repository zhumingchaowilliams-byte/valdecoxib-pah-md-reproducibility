#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""15_pdb_scan.py v2 —— 四靶点共晶结构选型（RCSB 实查，不凭记忆）

流程：
  1. 按 UniProt + 人源(9606) + X 射线 + 分辨率<=2.5 取条目
  2. 汇总这些条目里出现的全部非聚合物组分（mol_definition）
  3. 批量取组分 SMILES 与重原子数，筛出磺胺类（S(=O)(=O)-N）
  4. 对每个磺胺组分反查条目，按分辨率取前 2 个
  5. 补分辨率、年份与是否含 ZN（CA 必需）

输出 results/pdb_candidates.tsv
"""
import json, os, re, ssl, sys, time
import urllib.request

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results", "pdb_candidates.tsv")
CTX = ssl.create_default_context()
OPENER = urllib.request.build_opener(urllib.request.ProxyHandler({}),
                                     urllib.request.HTTPSHandler(context=CTX))
UA = {"Content-Type": "application/json", "User-Agent": "nt-pdb-scan/2.0"}

TARGETS = {
    "CA2":   {"uniprot": "P00918", "need_zn": True},
    "CA12":  {"uniprot": "O43570", "need_zn": True},
    "CA4":   {"uniprot": "P22748", "need_zn": True},
    "PTGS2": {"uniprot": "P35354", "need_zn": False},
}
DRUGS = {"CEL": "celecoxib", "COX": "valdecoxib", "5CH": "etoricoxib"}

def post(url, payload):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers=UA, method="POST")
    with OPENER.open(req, timeout=90) as r:
        return json.load(r)

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "nt-pdb-scan/2.0"})
    last = None
    for _ in range(3):
        try:
            with OPENER.open(req, timeout=60) as r:
                return json.load(r)
        except Exception as e:
            last = e
            time.sleep(1.5)
    raise last

def gene_nodes(uniprot):
    return [
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": uniprot}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entity_source_organism.taxonomy_lineage.id",
            "operator": "exact_match", "value": "9606"}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "exptl.method", "operator": "exact_match", "value": "X-RAY DIFFRACTION"}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.resolution_combined",
            "operator": "less_or_equal", "value": 2.5}},
    ]

def search(nodes, ret, rows=200, sort=None):
    ro = {"paginate": {"start": 0, "rows": rows}, "results_content_type": ["experimental"]}
    if sort:
        ro["sort"] = sort
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
         "return_type": ret, "request_options": ro}
    r = post("https://search.rcsb.org/rcsbsearch/v2/query", q)
    return [x["identifier"] for x in r.get("result_set", [])]

SULF = re.compile(r"S\(=O\)\(=O\)N|S\(N\)\(=O\)=O")

def batch_comps(ids):
    out = {}
    for i in range(0, len(ids), 150):
        chunk = ids[i:i + 150]
        q = ('{ chem_comps(comp_ids: %s) { chem_comp { id name formula } '
             'rcsb_chem_comp_descriptor { SMILES } rcsb_chem_comp_info { atom_count_heavy } } }'
             % json.dumps(chunk))
        try:
            d = post("https://data.rcsb.org/graphql", {"query": q})
        except Exception as e:
            print(f"    组分批量查询失败 {e}", file=sys.stderr)
            continue
        for it in (d.get("data", {}) or {}).get("chem_comps", []) or []:
            cc, desc, info = it.get("chem_comp") or {}, it.get("rcsb_chem_comp_descriptor") or {}, it.get("rcsb_chem_comp_info") or {}
            out[cc.get("id")] = dict(name=cc.get("name") or "", formula=cc.get("formula") or "",
                                     smiles=desc.get("SMILES") or "", heavy=info.get("atom_count_heavy"))
    return out

def main():
    rows = []
    for gene, spec in TARGETS.items():
        print(f"[{gene}] {spec['uniprot']}", file=sys.stderr)
        base = gene_nodes(spec["uniprot"])
        ent_all = search(base, "entry", rows=5000)
        comps = search(base, "mol_definition", rows=2000)
        info = batch_comps(comps)
        print(f"  条目 {len(ent_all)}；非聚合物组分 {len(comps)}", file=sys.stderr)
        sulf = {c: v for c, v in info.items()
                if v["heavy"] and 12 <= v["heavy"] <= 60 and SULF.search(v["smiles"].replace(" ", ""))}
        print(f"  磺胺类组分（12-60 重原子）{len(sulf)} 个", file=sys.stderr)

        for cid, dname in DRUGS.items():
            if cid not in comps:
                continue
            nodes = base + [{"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_nonpolymer_entity_annotation.comp_id",
                "operator": "exact_match", "value": cid}}]
            try:
                hits = search(nodes, "entry", rows=20,
                              sort=[{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}])
            except Exception:
                hits = []
            for eid in hits[:3]:
                v = info.get(cid) or {}
                rows.append(dict(gene=gene, pdb=eid, ligand=cid, ligand_name=v.get("name", dname),
                                 heavy=v.get("heavy"), smiles=(v.get("smiles") or "")[:100],
                                 kind="受试药物共晶"))
            print(f"    {dname}({cid}) 共晶 {len(hits)} 个", file=sys.stderr)

        top = sorted(sulf.items(), key=lambda kv: -(kv[1]["heavy"] or 0))[:15]
        got = 0
        for cid, v in top:
            nodes = base + [{"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_nonpolymer_entity_annotation.comp_id",
                "operator": "exact_match", "value": cid}}]
            try:
                hits = search(nodes, "entry", rows=10,
                              sort=[{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}])
            except Exception:
                continue
            if not hits:
                continue
            got += 1
            for eid in hits[:2]:
                rows.append(dict(gene=gene, pdb=eid, ligand=cid, ligand_name=v["name"],
                                 heavy=v["heavy"], smiles=(v["smiles"] or "")[:100], kind="磺胺共晶"))
        print(f"  有共晶的磺胺配体 {got} 个", file=sys.stderr)

    seen, uniq = set(), []
    for r in rows:
        k = (r["gene"], r["pdb"])
        if k in seen:
            continue
        seen.add(k)
        uniq.append(r)

    for r in uniq:
        try:
            e = get(f"https://data.rcsb.org/rest/v1/core/entry/{r['pdb']}")
            r["resolution"] = (e.get("rcsb_entry_info", {}).get("resolution_combined") or [None])[0]
            r["year"] = (e.get("rcsb_accession_info", {}).get("initial_release_date") or "")[:4]
            zn = "否"
            for nid in (e.get("rcsb_entry_container_identifiers", {}).get("non_polymer_entity_ids") or []):
                try:
                    ne = get(f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{r['pdb']}/{nid}")
                    if (ne.get("pdbx_entity_nonpoly", {}) or {}).get("comp_id") in ("ZN", "ZN2"):
                        zn = "是"
                except Exception:
                    pass
            r["zn"] = zn
        except Exception:
            r["resolution"], r["year"], r["zn"] = None, "", "?"

    cols = ["gene", "pdb", "resolution", "year", "ligand", "ligand_name", "heavy", "zn", "kind", "smiles"]
    uniq.sort(key=lambda r: (r["gene"], r["resolution"] if r["resolution"] else 9))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="") as f:
        f.write("\t".join(cols) + "\n")
        for r in uniq:
            f.write("\t".join("" if r.get(c) is None else str(r[c]) for c in cols) + "\n")
    print(f"\n写出 {OUT}（{len(uniq)} 行）")

    for gene in TARGETS:
        sub = [r for r in uniq if r["gene"] == gene]
        sub.sort(key=lambda r: (r["resolution"] if r["resolution"] else 9))
        print(f"\n=== {gene} 候选 {len(sub)} 条（前 12）===")
        for r in sub[:12]:
            res = f"{r['resolution']:.2f}" if r["resolution"] else " NA "
            print(f"  {r['pdb']}  {res}Å  {r['ligand']}  {r['heavy']}重原子  Zn={r['zn']}  "
                  f"{r['kind']}  {r['ligand_name'][:36]}")

if __name__ == "__main__":
    main()

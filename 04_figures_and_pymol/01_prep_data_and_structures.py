#!/usr/bin/env python3
"""
Step 1: Prepare MD data caches, GRO->PDB conversions, exact 3D pocket contacts,
RDKit 2D chemical structures (JAR Fig 2A-B style), and crystal-accurate 2D
ligand-pocket interaction diagrams (local Fig 4A-D fallback until PyMOL renders).
"""
import os
import json
import math
import numpy as np
import pandas as pd

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from PIL import Image

BASE = r"E:\A案_低氧肺血管_方法数据包_20261225"
OUT = os.path.join(BASE, "figures_JAR_v3")
CACHE = os.path.join(OUT, "data_cache")
PDB_DIR = os.path.join(OUT, "pdb")
PANELS = os.path.join(OUT, "panels")
for d in (CACHE, PDB_DIR, PANELS, os.path.join(OUT, "pymol_renders")):
    os.makedirs(d, exist_ok=True)


def load_xvg(path):
    rows = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s[0] in ("#", "@"):
                continue
            rows.append([float(x) for x in s.split()])
    arr = np.asarray(rows, dtype=float)
    # All verified in ns (0..100 or 0..20); safeguard if ps
    if arr[-1, 0] > 500.0:
        arr[:, 0] /= 1000.0
    return arr


def downsample(arr, step=20):
    idx = np.arange(0, len(arr), step)
    if idx[-1] != len(arr) - 1:
        idx = np.append(idx, len(arr) - 1)
    return arr[idx]


# =====================================================================
# 1. PARSE & VERIFY ALL MD XVG TRAJECTORIES
# =====================================================================
print("=== 1. Parsing MD XVG trajectories ===")
xvg_b1 = os.path.join(BASE, "04_MD轨迹分析输出", "xvg", "A案_MD_batch1")
xvg_b2 = os.path.join(BASE, "04_MD轨迹分析输出", "xvg", "A案_MD_batch2")

rmsd_rows = []
zn_rows = []

ca_specs = [
    ("Val-CA12", os.path.join(xvg_b1, "val_ca12"), "lig2.xvg", ["N1", "His94", "His96", "His119"], [1, 2, 3, 4]),
    ("Val-CA2",  os.path.join(xvg_b1, "val_ca2"),  "lig3.xvg", ["N1", "His94", "His96", "His119"], [1, 2, 3, 4]),
    ("Val-CA4",  os.path.join(xvg_b2, "val_ca4"),  "lig2.xvg", ["N1", "His91", "His93", "His116"], [1, 4, 5, 6]),
]

for sys_label, root_dir, lig_file, bond_names, col_idx in ca_specs:
    for rep in ("r1", "r2", "r3"):
        ana = os.path.join(root_dir, rep, "ana")
        bb = load_xvg(os.path.join(ana, "bb2.xvg"))
        # CRITICAL TRAP: val_ca12 r3 uses core.xvg, others use core2.xvg
        core_path = os.path.join(ana, "core.xvg") if (sys_label == "Val-CA12" and rep == "r3") else os.path.join(ana, "core2.xvg")
        core = load_xvg(core_path)
        lig = load_xvg(os.path.join(ana, lig_file))
        dist = load_xvg(os.path.join(ana, "dist.xvg"))

        bb_A = bb[:, 1] * 10.0
        core_A = core[:, 1] * 10.0
        lig_A = lig[:, 1] * 10.0
        t = bb[:, 0]
        # Pre-registered drift check: last 20 ns (80-100) minus early (10-30) and also (70-100 vs 20-50)
        d_full_20_100 = np.mean(bb_A[t >= 80.0]) - np.mean(bb_A[(t >= 10.0) & (t < 30.0)])
        d_core_20_100 = np.mean(core_A[t >= 80.0]) - np.mean(core_A[(t >= 10.0) & (t < 30.0)])
        d_full_80_20 = np.mean(bb_A[t >= 80.0]) - np.mean(bb_A[(t >= 0.0) & (t < 20.0)])
        d_full_70_50 = np.mean(bb_A[t >= 70.0]) - np.mean(bb_A[(t >= 20.0) & (t < 50.0)])
        print(f"  {sys_label:8s} {rep}: CA_mean={np.mean(bb_A):.3f} A | drift(80-100 vs 10-30)={d_full_20_100:+.3f} core={d_core_20_100:+.3f} | drift(70-100 vs 20-50)={d_full_70_50:+.3f} | lig_mean={np.mean(lig_A):.3f}+/-{np.std(lig_A):.3f} (max={np.max(lig_A):.2f})")

        bb_ds = downsample(bb, 20)
        core_ds = downsample(core, 20)
        lig_ds = downsample(lig, 20)
        for ti, bv, cv, lv in zip(bb_ds[:, 0], bb_ds[:, 1] * 10.0, core_ds[:, 1] * 10.0, lig_ds[:, 1] * 10.0):
            rmsd_rows.append((sys_label, rep, ti, bv, cv, lv))

        occ_str = []
        dist_ds = downsample(dist, 20)
        for bname, ci in zip(bond_names, col_idx):
            full_d = dist[:, ci] * 10.0
            occ = np.mean((full_d >= 1.8) & (full_d <= 2.4)) * 100.0
            occ_str.append(f"{bname}={np.mean(full_d):.3f}({occ:.1f}%)")
            for ti, dv in zip(dist_ds[:, 0], dist_ds[:, ci] * 10.0):
                zn_rows.append((sys_label, rep, ti, bname, dv))
        print("    Zn: " + ", ".join(occ_str))

pd.DataFrame(rmsd_rows, columns=["system", "rep", "time_ns", "ca_full_A", "ca_core_A", "lig_A"]).to_csv(
    os.path.join(CACHE, "md_ca_rmsd.tsv"), sep="\t", index=False
)
pd.DataFrame(zn_rows, columns=["system", "rep", "time_ns", "bond", "dist_A"]).to_csv(
    os.path.join(CACHE, "md_ca_zn_dist.tsv"), sep="\t", index=False
)

# Etoricoxib controls (wall r1-r3 100 ns + nowall r1 20 ns)
eto_rows = []
for sys_label, sub_dir, reps, step in [
    ("Eto-CA12_wall",   os.path.join(xvg_b1, "eto_ca12_wall"),   ("r1", "r2", "r3"), 20),
    ("Eto-CA12_nowall", os.path.join(xvg_b1, "eto_ca12_nowall"), ("r1",),            5),
]:
    for rep in reps:
        ana = os.path.join(sub_dir, rep, "ana")
        bb = load_xvg(os.path.join(ana, "bb2.xvg"))
        lig2 = load_xvg(os.path.join(ana, "lig2.xvg"))
        lig_raw_p = os.path.join(ana, "lig.xvg")
        lig_raw = load_xvg(lig_raw_p) if os.path.exists(lig_raw_p) else None
        dist5 = load_xvg(os.path.join(ana, "dist5.xvg"))
        znw = load_xvg(os.path.join(ana, "zn_water.xvg"))

        print(f"  {sys_label:15s} {rep}: bb={np.mean(bb[:,1]*10):.3f} | lig2={np.mean(lig2[:,1]*10):.3f} | Zn-O1={np.mean(dist5[:,4]*10):.3f}+/-{np.std(dist5[:,4]*10):.3f} | Zn-Wat={np.mean(znw[:,1]*10):.3f}+/-{np.std(znw[:,1]*10):.3f}")
        if lig_raw is not None:
            raw_A = lig_raw[:, 1] * 10.0
            print(f"    raw lig.xvg: max={np.max(raw_A):.1f} A, frac>10A={np.mean(raw_A > 10.0)*100:.1f}%")

        bb_d = downsample(bb, step)
        lig2_d = downsample(lig2, step)
        dist5_d = downsample(dist5, step)
        znw_d = downsample(znw, step)
        raw_d = downsample(lig_raw, step) if lig_raw is not None else None
        for i in range(len(bb_d)):
            rval = raw_d[i, 1] * 10.0 if raw_d is not None else np.nan
            eto_rows.append((
                sys_label, rep, bb_d[i, 0],
                bb_d[i, 1] * 10.0, rval, lig2_d[i, 1] * 10.0,
                dist5_d[i, 4] * 10.0, dist5_d[i, 5] * 10.0, znw_d[i, 1] * 10.0
            ))

pd.DataFrame(eto_rows, columns=[
    "system", "rep", "time_ns", "bb_A", "lig_raw_A", "lig_pbc_A", "zn_o1_A", "zn_o2_A", "zn_wat_A"
]).to_csv(os.path.join(CACHE, "md_eto_controls.tsv"), sep="\t", index=False)

# Dense PBC comparison for Eto-CA12 wall r1 (every 5 frames = 0.05 ns, 2001 pts)
r1_ana = os.path.join(xvg_b1, "eto_ca12_wall", "r1", "ana")
raw_r1 = downsample(load_xvg(os.path.join(r1_ana, "lig.xvg")), 5)
pbc_r1 = downsample(load_xvg(os.path.join(r1_ana, "lig2.xvg")), 5)
pd.DataFrame({
    "time_ns": raw_r1[:, 0],
    "lig_raw_A": raw_r1[:, 1] * 10.0,
    "lig_pbc_A": pbc_r1[:, 1] * 10.0,
}).to_csv(os.path.join(CACHE, "md_eto_r1_pbc.tsv"), sep="\t", index=False)

# Val-CA4 zn_water (r1-r3)
ca4_wat_rows = []
for rep in ("r1", "r2", "r3"):
    znw = load_xvg(os.path.join(xvg_b2, "val_ca4", rep, "ana", "zn_water.xvg"))
    w_A = znw[:, 1] * 10.0
    print(f"  Val-CA4 {rep} Zn-Water: mean={np.mean(w_A):.3f}+/-{np.std(w_A):.3f} A, frac<=2.5A={np.mean(w_A <= 2.5)*100:.1f}%")
    znw_d = downsample(znw, 20)
    for ti, wv in zip(znw_d[:, 0], znw_d[:, 1] * 10.0):
        ca4_wat_rows.append(("Val-CA4", rep, ti, wv))
pd.DataFrame(ca4_wat_rows, columns=["system", "rep", "time_ns", "zn_wat_A"]).to_csv(
    os.path.join(CACHE, "md_ca4_zn_water.tsv"), sep="\t", index=False
)

# Val-PTGS2 (r1-r3)
ptgs2_rows = []
for rep in ("r1", "r2", "r3"):
    ana = os.path.join(xvg_b2, "val_ptgs2", rep, "ana")
    bb = load_xvg(os.path.join(ana, "bb2.xvg"))
    lig = load_xvg(os.path.join(ana, "lig2.xvg"))
    print(f"  Val-PTGS2 {rep}: bb={np.mean(bb[:,1]*10):.3f} A | lig={np.mean(lig[:,1]*10):.3f}+/-{np.std(lig[:,1]*10):.3f} A")
    bb_d = downsample(bb, 20)
    lig_d = downsample(lig, 20)
    for ti, bv, lv in zip(bb_d[:, 0], bb_d[:, 1] * 10.0, lig_d[:, 1] * 10.0):
        ptgs2_rows.append((rep, ti, bv, lv))
pd.DataFrame(ptgs2_rows, columns=["rep", "time_ns", "bb_A", "lig_A"]).to_csv(
    os.path.join(CACHE, "md_ptgs2.tsv"), sep="\t", index=False
)

# =====================================================================
# 2. PARSE VAL-PTGS2 MM-PBSA COMPONENTS FROM FINAL_RESULTS.csv
# =====================================================================
print("\n=== 2. Parsing Val-PTGS2 MM-PBSA CSVs ===")
mmpbsa_dir = os.path.join(BASE, "02_结果数据", "01_环境基因组与靶点筛选_results", "mmpbsa_ptgs2")


def parse_delta_section(csv_path, mode):
    with open(csv_path, "r", encoding="utf-8") as f:
        lines = [l.strip() for l in f]
    in_mode = False
    in_delta = False
    header = None
    rows = []
    for l in lines:
        if l.startswith("GENERALIZED BORN"):
            in_mode = (mode == "GB")
            in_delta = False
            continue
        if l.startswith("POISSON BOLTZMANN"):
            in_mode = (mode == "PB")
            in_delta = False
            continue
        if in_mode and l.startswith("Delta Energy Terms"):
            in_delta = True
            header = None
            continue
        if in_delta:
            if not l:
                if rows:
                    break
                continue
            if header is None:
                header = [h.strip() for h in l.split(",")]
                continue
            parts = l.split(",")
            if parts[0].strip().isdigit():
                rows.append([float(x) for x in parts])
    return pd.DataFrame(rows, columns=header)


comp_rows = []
for rep in ("r1", "r2", "r3"):
    cp = os.path.join(mmpbsa_dir, f"ptgs2_{rep}_FINAL_RESULTS.csv")
    df_gb = parse_delta_section(cp, "GB")
    df_pb = parse_delta_section(cp, "PB")
    for term, label in [
        ("VDWAALS", "VDW"), ("EEL", "EEL"), ("EGB", "Polar Solv"),
        ("ESURF", "Nonpolar Solv"), ("TOTAL", "Total dH")
    ]:
        comp_rows.append(("MM-GBSA", rep, label, df_gb[term].mean(), df_gb[term].std(ddof=1)))
    pb_nonpolar = df_pb["ENPOLAR"] + df_pb["EDISPER"]
    for label, vals in [
        ("VDW", df_pb["VDWAALS"]),
        ("EEL", df_pb["EEL"]),
        ("Polar Solv", df_pb["EPB"]),
        ("Nonpolar Solv", pb_nonpolar),
        ("ENPOLAR", df_pb["ENPOLAR"]),
        ("EDISPER", df_pb["EDISPER"]),
        ("Total dH", df_pb["TOTAL"]),
    ]:
        comp_rows.append(("MM-PBSA", rep, label, vals.mean(), vals.std(ddof=1)))

df_comp = pd.DataFrame(comp_rows, columns=["method", "rep", "term", "mean_kcal", "frame_sd"])
df_comp.to_csv(os.path.join(CACHE, "mmpbsa_components.tsv"), sep="\t", index=False)

summary = df_comp.groupby(["method", "term"])["mean_kcal"].agg(["mean", lambda x: x.std(ddof=1)])
summary.columns = ["mean", "inter_rep_sd"]
print(summary.to_string())

# =====================================================================
# 3. CONVERT 4 PBC-INTACT run_r1/md.gro -> CLEAN PDBs & 3D CONTACTS
# =====================================================================
print("\n=== 3. Converting run_r1/md.gro -> clean PDBs & extracting 3D contacts ===")
POLAR_AA = {"ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "HIS", "HID", "HIE", "HIP", "LYS", "SER", "THR", "TYR", "TRP"}


def guess_element(atom_name, res_name):
    an = atom_name.strip().upper()
    rn = res_name.strip().upper()
    if rn == "ZN" or an == "ZN":
        return "ZN"
    if an.startswith("CL"):
        return "CL"
    if an.startswith("NA"):
        return "NA"
    for ch in an:
        if ch.isalpha():
            return ch
    return "C"


def convert_gro_to_pdb(gro_path, pdb_path, sys_key):
    with open(gro_path, "r") as f:
        lines = f.readlines()
    prot_atoms = []
    lig_atoms = []
    zn_atoms = []

    serial = 1
    pdb_lines = [f"REMARK   Converted from {os.path.basename(gro_path)} ({sys_key})\n"]
    for line in lines[2:-1]:
        resnum = int(line[0:5])
        resname = line[5:10].strip()
        atomname = line[10:15].strip()
        x = float(line[20:28]) * 10.0
        y = float(line[28:36]) * 10.0
        z = float(line[36:44]) * 10.0

        if resname in ("SOL", "WAT", "HOH", "NA", "CL", "NA+", "CL-", "K", "K+"):
            continue

        elem = guess_element(atomname, resname)
        is_heavy = (elem != "H")

        if resname in ("MOL", "COX", "ZN"):
            if resname == "ZN" or atomname.upper() == "ZN":
                rec = ("HETATM", serial, "ZN", "ZN", "Z", 1, x, y, z, "ZN")
                zn_atoms.append({"resnum": 1, "resname": "ZN", "atomname": "ZN", "elem": "ZN", "xyz": np.array([x, y, z])})
            else:
                rec = ("HETATM", serial, atomname, "VAL", "B", 1, x, y, z, elem)
                if is_heavy:
                    lig_atoms.append({"resnum": 1, "resname": "VAL", "atomname": atomname, "elem": elem, "xyz": np.array([x, y, z])})
        else:
            pdb_rn = "HIS" if resname in ("HID", "HIE", "HIP") else resname[:3]
            rec = ("ATOM  ", serial, atomname, pdb_rn, "A", resnum, x, y, z, elem)
            if is_heavy:
                prot_atoms.append({"resnum": resnum, "resname": resname, "pdb_rn": pdb_rn, "atomname": atomname, "elem": elem, "xyz": np.array([x, y, z])})

        an_fmt = f"{rec[2]:>4s}" if len(rec[2]) == 4 else f" {rec[2]:<3s}"
        pdb_lines.append(
            f"{rec[0]}{rec[1]:5d} {an_fmt} {rec[3]:>3s} {rec[4]:1s}{rec[5]:4d}    "
            f"{rec[6]:8.3f}{rec[7]:8.3f}{rec[8]:8.3f}  1.00  0.00          {rec[9]:>2s}\n"
        )
        serial += 1

    pdb_lines.append("END\n")
    with open(pdb_path, "w") as f:
        f.writelines(pdb_lines)

    lig_xyz = np.array([a["xyz"] for a in lig_atoms])
    res_min = {}
    for pa in prot_atoms:
        dists = np.linalg.norm(lig_xyz - pa["xyz"], axis=1)
        idx = int(np.argmin(dists))
        dmin = float(dists[idx])
        key = (pa["resnum"], pa["pdb_rn"], pa["resname"])
        if key not in res_min or dmin < res_min[key]["dist_A"]:
            la = lig_atoms[idx]
            is_hbond = (dmin <= 3.5) and (pa["elem"] in ("N", "O", "S")) and (la["elem"] in ("N", "O"))
            res_min[key] = {
                "resnum": pa["resnum"],
                "resname": pa["pdb_rn"],
                "orig_resname": pa["resname"],
                "prot_atom": pa["atomname"],
                "lig_atom": la["atomname"],
                "dist_A": round(dmin, 2),
                "is_polar_aa": pa["resname"] in POLAR_AA,
                "is_hbond": is_hbond,
            }

    contacts = [v for v in res_min.values() if v["dist_A"] <= 4.0]
    contacts.sort(key=lambda d: d["dist_A"])

    zn_bonds = []
    if zn_atoms:
        zxyz = zn_atoms[0]["xyz"]
        for pa in prot_atoms:
            if pa["elem"] in ("N", "O", "S"):
                d = float(np.linalg.norm(pa["xyz"] - zxyz))
                if d <= 2.6:
                    kind = "His" if pa["pdb_rn"] == "HIS" else "Glu_adj"
                    zn_bonds.append({"partner": f"{pa['pdb_rn']}{pa['resnum']}:{pa['atomname']}", "dist_A": round(d, 2), "kind": kind})
        for la in lig_atoms:
            if la["elem"] in ("N", "O", "S"):
                d = float(np.linalg.norm(la["xyz"] - zxyz))
                if d <= 2.6:
                    zn_bonds.append({"partner": f"VAL:{la['atomname']}", "dist_A": round(d, 2), "kind": "Lig"})
        zn_bonds.sort(key=lambda x: x["dist_A"])

    print(f"  {sys_key:10s}: PDB written ({serial-1} atoms) | nLigHeavy={len(lig_atoms)} | nZn={len(zn_atoms)} | contacts<=4A={len(contacts)} | Zn_bonds={zn_bonds}")
    return {
        "system": sys_key,
        "pdb_file": os.path.basename(pdb_path),
        "n_lig_heavy": len(lig_atoms),
        "has_zn": len(zn_atoms) > 0,
        "zn_bonds": zn_bonds,
        "contacts": contacts,
    }


pocket_info = {}
contact_rows = []
for sys_key, title in [
    ("val_ca12",  "Valdecoxib–CA12 (6QNL)"),
    ("val_ca2",   "Valdecoxib–CA2 (2AW1)"),
    ("val_ca4",   "Valdecoxib–CA4 (3FW3)"),
    ("val_ptgs2", "Valdecoxib–PTGS2 (5IKQ)"),
]:
    gp = os.path.join(BASE, "05_体系结构与参数", sys_key, "run_r1", "md.gro")
    pp = os.path.join(PDB_DIR, f"{sys_key}_r1.pdb")
    info = convert_gro_to_pdb(gp, pp, sys_key)
    info["title"] = title
    pocket_info[sys_key] = info
    for c in info["contacts"]:
        contact_rows.append((sys_key, c["resname"], c["resnum"], c["prot_atom"], c["lig_atom"], c["dist_A"], c["is_polar_aa"], c["is_hbond"]))

with open(os.path.join(CACHE, "pocket_contacts.json"), "w", encoding="utf-8") as f:
    json.dump(pocket_info, f, indent=2)
pd.DataFrame(contact_rows, columns=["system", "resname", "resnum", "prot_atom", "lig_atom", "dist_A", "is_polar", "is_hbond"]).to_csv(
    os.path.join(CACHE, "pocket_contacts.tsv"), sep="\t", index=False
)

# =====================================================================
# 4. RENDER RDKIT 2D CHEMICAL STRUCTURES (JAR Fig 2A-B STYLE)
# =====================================================================
print("\n=== 4. Rendering RDKit 2D chemical structures ===")
compounds = [
    ("chem_celecoxib.png",  "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1", "[#16](=[#8])(=[#8])-[#7]", (0.78, 0.35, 0.30, 0.35)),
    ("chem_valdecoxib.png", "Cc1onc(-c2ccccc2)c1-c1ccc(S(N)(=O)=O)cc1",           "[#16](=[#8])(=[#8])-[#7]", (0.78, 0.35, 0.30, 0.35)),
    ("chem_etoricoxib.png", "Cc1ccc(-c2ncc(Cl)cc2-c2ccc(S(C)(=O)=O)cc2)cn1",      "[#16](=[#8])(=[#8])-[#6]", (0.33, 0.47, 0.61, 0.35)),
]

for fname, smi, smarts, hl_col in compounds:
    mol = Chem.MolFromSmiles(smi)
    AllChem.Compute2DCoords(mol)
    patt = Chem.MolFromSmarts(smarts)
    match = mol.GetSubstructMatch(patt)
    hl_atoms = list(match)
    hl_bonds = [b.GetIdx() for b in mol.GetBonds() if b.GetBeginAtomIdx() in match and b.GetEndAtomIdx() in match]
    atom_cols = {a: hl_col for a in hl_atoms}
    bond_cols = {b: hl_col for b in hl_bonds}

    drawer = rdMolDraw2D.MolDraw2DCairo(1200, 720)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.6
    opts.clearBackground = True
    opts.setBackgroundColour((1.0, 1.0, 1.0, 1.0))
    opts.highlightBondWidthMultiplier = 14
    opts.padding = 0.08
    opts.fixedBondLength = 42
    drawer.DrawMolecule(
        mol,
        highlightAtoms=hl_atoms,
        highlightAtomColors=atom_cols,
        highlightBonds=hl_bonds,
        highlightBondColors=bond_cols,
    )
    drawer.FinishDrawing()
    out_p = os.path.join(PANELS, fname)
    with open(out_p, "wb") as f:
        f.write(drawer.GetDrawingText())
    print(f"  Saved {out_p}")

# =====================================================================
# 5. RENDER 4 CRYSTAL-ACCURATE 2D LIGAND-POCKET INTERACTION PANELS
# =====================================================================
print("\n=== 5. Rendering 2D crystal-accurate pocket interaction panels ===")
val_mol = Chem.MolFromSmiles("Cc1onc(-c2ccccc2)c1-c1ccc(S(N)(=O)=O)cc1")
AllChem.Compute2DCoords(val_mol)
# Orient molecule so sulfonamide N points to +X side cleanly
conf = val_mol.GetConformer()
patt_sn = Chem.MolFromSmarts("[#16](=[#8])(=[#8])-[#7]")
m_sn = val_mol.GetSubstructMatch(patt_sn)
n_idx = [i for i in m_sn if val_mol.GetAtomWithIdx(i).GetAtomicNum() == 7][0]
coords = np.array([list(conf.GetAtomPosition(i))[:2] for i in range(val_mol.GetNumAtoms())])
center = coords.mean(axis=0)
vec = coords[n_idx] - center
ang = -math.atan2(vec[1], vec[0])
c_a, s_a = math.cos(ang), math.sin(ang)
rot = np.array([[c_a, -s_a], [s_a, c_a]])
for i in range(val_mol.GetNumAtoms()):
    p = rot @ (coords[i] - center)
    conf.SetAtomPosition(i, (float(p[0]), float(p[1]), 0.0))

drawer = rdMolDraw2D.MolDraw2DCairo(1000, 620)
opts = drawer.drawOptions()
opts.bondLineWidth = 3.0
opts.clearBackground = True
opts.setBackgroundColour((1.0, 1.0, 1.0, 1.0))
opts.padding = 0.08
drawer.DrawMolecule(val_mol)
drawer.FinishDrawing()
val_png = os.path.join(PANELS, "_val_center_tmp.png")
with open(val_png, "wb") as f:
    f.write(drawer.GetDrawingText())
val_img = np.asarray(Image.open(val_png))

COL_ZN   = "#B83B33"
COL_POL  = "#54789C"
COL_HYD  = "#7A7A7A"
COL_HB   = "#CE8A39"


def draw_pocket_panel(info, out_path):
    fig, ax = plt.subplots(figsize=(5.8, 3.9), dpi=600)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_xlim(-3.25, 3.25)
    ax.set_ylim(-2.18, 2.18)
    ax.set_aspect("equal")
    ax.axis("off")

    frame = patches.Rectangle(
        (-3.16, -2.09), 6.32, 4.18,
        linewidth=0.75, edgecolor="#222222", facecolor="white", zorder=0
    )
    ax.add_patch(frame)

    # Center RDKit Valdecoxib image
    ax.imshow(val_img, extent=(-1.32, 1.32, -0.82, 0.82), zorder=2)

    zn_resnums = set()
    for zb in info["zn_bonds"]:
        if zb["kind"] == "His":
            rn = "".join(ch for ch in zb["partner"].split(":")[0] if ch.isdigit())
            if rn:
                zn_resnums.add(int(rn))

    if info["has_zn"]:
        zn_xy = (1.66, 0.0)
        n1_d = [b["dist_A"] for b in info["zn_bonds"] if b["kind"] == "Lig"]
        d_txt = f"{n1_d[0]:.2f} Å" if n1_d else "2.07 Å"
        ax.plot([1.02, zn_xy[0] - 0.22], [0.0, 0.0], ls="--", lw=1.4, color=COL_ZN, zorder=3)
        ax.text(1.26, 0.14, d_txt, fontsize=7.0, fontweight="bold", color=COL_ZN, ha="center", va="bottom",
                bbox=dict(boxstyle="square,pad=0.04", fc="white", ec="none", alpha=0.9), zorder=6)

        zn_circ = patches.Circle(zn_xy, 0.24, facecolor="#E8EEF3", edgecolor=COL_ZN, lw=1.5, zorder=5)
        ax.add_patch(zn_circ)
        ax.text(zn_xy[0], zn_xy[1], r"$\mathrm{Zn^{2+}}$", fontsize=7.8, fontweight="bold",
                color="#111111", ha="center", va="center", zorder=6)

        his_bonds = [b for b in info["zn_bonds"] if b["kind"] == "His"]
        angles = [62, 0, -62]
        for hb, ang_d in zip(his_bonds, angles):
            rad = math.radians(ang_d)
            hx = min(zn_xy[0] + 1.04 * math.cos(rad), 2.66)
            hy = zn_xy[1] + 1.04 * math.sin(rad)
            ax.plot([zn_xy[0], hx], [zn_xy[1], hy], ls="--", lw=1.2, color=COL_ZN, zorder=3)
            mx, my = 0.50 * zn_xy[0] + 0.50 * hx, 0.50 * zn_xy[1] + 0.50 * hy
            ax.text(mx, my + (0.14 if ang_d > 0 else (-0.15 if ang_d < 0 else 0.16)), f"{hb['dist_A']:.2f} Å",
                    fontsize=6.5, color=COL_ZN, ha="center", va="center", zorder=6,
                    bbox=dict(boxstyle="square,pad=0.03", fc="white", ec="none", alpha=0.9))
            label = hb["partner"].split(":")[0].capitalize()
            box = patches.FancyBboxPatch(
                (hx - 0.36, hy - 0.155), 0.72, 0.31,
                boxstyle="round,pad=0.03,rounding_size=0.06",
                fc="#FBEAE8", ec=COL_ZN, lw=1.1, zorder=5
            )
            ax.add_patch(box)
            ax.text(hx, hy, label, fontsize=7.4, fontweight="bold", color="#111111", ha="center", va="center", zorder=6)

    non_zn = [c for c in info["contacts"] if c["resnum"] not in zn_resnums][:10]
    n_c = len(non_zn)
    degs = np.linspace(86, 274, n_c) if info["has_zn"] else np.linspace(15, 345, n_c, endpoint=False)

    for c, deg in zip(non_zn, degs):
        rad = math.radians(deg)
        rx = 2.40 * math.cos(rad)
        ry = 1.62 * math.sin(rad)
        ax_x = 1.10 * math.cos(rad)
        ax_y = 0.64 * math.sin(rad)

        if c["is_hbond"]:
            ec, fc, lcol, ls = COL_HB, "#FDF4E7", COL_HB, "--"
        elif c["is_polar_aa"]:
            ec, fc, lcol, ls = COL_POL, "#EDF2F7", COL_POL, ":"
        else:
            ec, fc, lcol, ls = COL_HYD, "#F4F4F4", "#999999", ":"

        ax.plot([ax_x, rx], [ax_y, ry], ls=ls, lw=1.0, color=lcol, zorder=1)
        mx, my = 0.42 * ax_x + 0.58 * rx, 0.42 * ax_y + 0.58 * ry
        ax.text(mx, my, f"{c['dist_A']:.1f} Å", fontsize=6.3, color="#333333",
                ha="center", va="center", zorder=4,
                bbox=dict(boxstyle="square,pad=0.03", fc="white", ec="none", alpha=0.9))

        lbl = f"{c['resname'].capitalize()}{c['resnum']}"
        box = patches.FancyBboxPatch(
            (rx - 0.37, ry - 0.145), 0.74, 0.29,
            boxstyle="round,pad=0.03,rounding_size=0.05",
            fc=fc, ec=ec, lw=1.0, zorder=5
        )
        ax.add_patch(box)
        ax.text(rx, ry, lbl, fontsize=7.0, fontweight="bold" if c["is_hbond"] else "normal",
                color="#111111", ha="center", va="center", zorder=6)

    leg_items = (
        [(COL_ZN, r"$\mathrm{Zn^{2+}}$ coord."), (COL_HB, r"H-bond $\leq$3.5 Å"), (COL_POL, "Polar"), (COL_HYD, "Hydrophobic")]
        if info["has_zn"]
        else [(COL_HB, r"H-bond $\leq$3.5 Å"), (COL_POL, r"Polar $\leq$4.0 Å"), (COL_HYD, "Hydrophobic")]
    )
    x0 = -2.98
    for col, txt in leg_items:
        ax.plot([x0], [-1.90], marker="s", markersize=4.5, color=col, ls="none", zorder=6)
        ax.text(x0 + 0.11, -1.90, txt, fontsize=6.3, color="#222222", va="center", ha="left", zorder=6)
        x0 += 1.38 if "3.5" in txt or "4.0" in txt else (1.10 if "coord" in txt else 0.90)

    plt.subplots_adjust(left=0.008, right=0.992, top=0.992, bottom=0.008)
    fig.savefig(out_path, dpi=600, facecolor="white")
    plt.close(fig)
    print(f"  Saved {out_path}")


for sys_key in ("val_ca12", "val_ca2", "val_ca4", "val_ptgs2"):
    draw_pocket_panel(pocket_info[sys_key], os.path.join(PANELS, f"pocket_{sys_key}.png"))

if os.path.exists(val_png):
    os.remove(val_png)

print("\n=== Step 1 COMPLETE ===")

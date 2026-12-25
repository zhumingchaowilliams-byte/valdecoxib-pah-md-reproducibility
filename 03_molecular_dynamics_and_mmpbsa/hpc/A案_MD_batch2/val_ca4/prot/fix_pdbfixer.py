#!/usr/bin/env python3
# fix_pdbfixer.py —— 用 pdbfixer 补齐缺失侧链重原子（不加缺失残基），输出全原子 PDB
import sys
from pdbfixer import PDBFixer
from openmm.app import PDBFile

src, dst = sys.argv[1], sys.argv[2]
f = PDBFixer(filename=src)
f.findMissingResidues()
if f.missingResidues:
    print("缺失残基段（不补）:", {k: len(v) for k, v in f.missingResidues.items()})
    f.missingResidues = {}
f.findNonstandardResidues()
if f.nonstandardResidues:
    print("非标准残基:", [(r.name, r.id) for r, _ in f.nonstandardResidues])
f.findMissingAtoms()
print("缺原子残基 %d 个，缺原子 %d 个" % (len(f.missingAtoms), sum(len(v) for v in f.missingAtoms.values())))
f.addMissingAtoms()
PDBFile.writeFile(f.topology, f.positions, open(dst, "w"))
print("写出", dst)

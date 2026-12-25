#!/usr/bin/env python3
# find_site.py <gro> [cut]
# 输出：Zn 原子号；2.6 A 内蛋白 N 原子号（resid+原子名）；配体 O1/O2/S1 原子号
import sys

gro = sys.argv[1]
cut = float(sys.argv[2]) if len(sys.argv) > 2 else 2.6
L = open(gro).read().splitlines()
n = int(L[1].split()[0])
atoms = []
for l in L[2:2 + n]:
    rn = l[5:10].strip()
    an = l[10:15].strip()
    num = int(l[15:20])
    x = float(l[20:28]); y = float(l[28:36]); z = float(l[36:44])
    atoms.append((num, rn, an, x, y, z))

zn = [a for a in atoms if a[2] == "ZN" or a[1] == "ZN"]
if not zn:
    sys.exit("no Zn")
zi = zn[0]
print("ZN %d" % zi[0])

def d(a, b):
    return ((a[3] - b[3]) ** 2 + (a[4] - b[4]) ** 2 + (a[5] - b[5]) ** 2) ** 0.5

ligres = set()
for a in atoms:
    if a[1] in ("ETO", "COX"):
        ligres.add(a[1])
ligres = sorted(ligres)
print("LIGRES " + ",".join(ligres))

for a in atoms:
    if a[1] in ligres:
        continue
    if a[1] == "SOL":
        continue
    if a[2] in ("N", "NE2", "ND1", "NE1", "NZ"):
        dd = d(a, zi)
        if dd <= cut:
            print("NCOORD %d %s %s %.3f" % (a[0], a[1], a[2], dd))

for a in atoms:
    if a[1] in ligres and a[2] in ("O1", "O2", "S1", "O3"):
        print("LIG %d %s %s %.3f" % (a[0], a[2], d(a, zi)))

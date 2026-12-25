#!/usr/bin/env python3
# mk_zn_water_ndx.py <gro> <out.ndx>
# 生成 [ ZN ] 与 [ WaterO ] 两个组（SOL 的 OW）
import sys
gro, out = sys.argv[1], sys.argv[2]
L = open(gro).read().splitlines()
n = int(L[1])
zn, ow = [], []
for l in L[2:2 + n]:
    rn = l[5:10].strip(); an = l[10:15].strip(); num = int(l[15:20])
    if an == "ZN" or rn == "ZN":
        zn.append(num)
    if rn == "SOL" and an == "OW":
        ow.append(num)
with open(out, "w") as f:
    f.write("[ ZN ]\n")
    for i in range(0, len(zn), 15):
        f.write(" ".join("%5d" % x for x in zn[i:i + 15]) + "\n")
    f.write("[ WaterO ]\n")
    for i in range(0, len(ow), 15):
        f.write(" ".join("%5d" % x for x in ow[i:i + 15]) + "\n")
print("ZN %d, WaterO %d -> %s" % (len(zn), len(ow), out))

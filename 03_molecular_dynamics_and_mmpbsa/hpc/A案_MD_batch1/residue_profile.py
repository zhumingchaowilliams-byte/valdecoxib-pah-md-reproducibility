#!/usr/bin/env python3
# residue_profile.py <多帧 gro>：统计配体 4 A 内接触残基（按出现帧次），并给出极性/非极性构成
import math
import sys
from collections import Counter

path = sys.argv[1]
LIGRES = {"MOL", "ETO", "COX", "UNL"}
SKIP = {"SOL", "NA", "CL", "ZN", "HOH", "WAT", "K", "MG", "CA"}
POLAR = {"ARG", "LYS", "ASP", "GLU", "GLN", "ASN", "SER", "THR", "TYR",
         "HIS", "HID", "HIE", "HIP", "CYS"}
L = open(path).read().splitlines()


def heavy(l):
    a = l[10:15].strip()
    return not (a.startswith("H") or (len(a) > 1 and a[0].isdigit() and a[1] == "H"))


def pos(l):
    return [float(l[20 + 8 * k:28 + 8 * k]) for k in range(3)]


i = 0
cnt = Counter()
nfr = 0
while i < len(L):
    try:
        n = int(L[i + 1])
    except (ValueError, IndexError):
        break
    at = L[i + 2:i + 2 + n]
    P, Q = [], []
    for l in at:
        rn = l[5:10].strip()
        an = l[10:15].strip().upper()
        if not heavy(l) or an.startswith("ZN"):
            continue
        if rn in LIGRES:
            Q.append(pos(l))
        elif rn not in SKIP:
            P.append((pos(l), "%s%s" % (rn, l[0:5].strip())))
    seen = set()
    for p, key in P:
        for q in Q:
            d2 = (p[0]-q[0])**2 + (p[1]-q[1])**2 + (p[2]-q[2])**2
            if d2 < 0.16:
                seen.add(key)
                break
    for k in seen:
        cnt[k] += 1
    nfr += 1
    i += 2 + n + 1

print("%s 帧数 %d，接触残基按出现帧次" % (path.split("/")[-1], nfr))
items = cnt.most_common()
for k, v in items:
    rn = "".join(ch for ch in k if ch.isalpha())[:3]
    tag = "极性" if rn.upper() in POLAR else "非极性"
    print("  %-8s %2d/%d  %s" % (k, v, nfr, tag))
np_ = sum(1 for k, v in items if "".join(ch for ch in k if ch.isalpha())[:3].upper() in POLAR)
print("小结：残基 %d 个，其中极性 %d、非极性 %d" % (len(items), np_, len(items) - np_))

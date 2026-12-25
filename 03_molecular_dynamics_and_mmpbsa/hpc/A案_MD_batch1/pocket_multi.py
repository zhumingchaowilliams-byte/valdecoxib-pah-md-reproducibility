#!/usr/bin/env python3
# pocket_multi.py <多帧 gro>：按残基名识别蛋白与配体，逐帧统计口袋占据
# 输出接触重原子对、埋藏配体重原子、接触残基数的均值 ± SD
import math
import sys

path = sys.argv[1]
LIGRES = {"MOL", "ETO", "COX", "UNL"}
SKIP = {"SOL", "NA", "CL", "ZN", "HOH", "WAT", "K", "MG", "CA"}
L = open(path).read().splitlines()


def heavy(l):
    a = l[10:15].strip()
    return not (a.startswith("H") or (len(a) > 1 and a[0].isdigit() and a[1] == "H"))


def pos(l):
    return [float(l[20 + 8 * k:28 + 8 * k]) for k in range(3)]


i = 0
pairs, buried, nresl = [], [], []
nlig = 0
while i < len(L):
    try:
        n = int(L[i + 1])
    except (ValueError, IndexError):
        break
    at = L[i + 2:i + 2 + n]
    P, Q, res = [], [], set()
    for l in at:
        rn = l[5:10].strip()
        an = l[10:15].strip().upper()
        if not heavy(l):
            continue
        # Zn 可能被并进配体残基（val_ca2 的 COX 内含 ZN），一律排除
        if an.startswith("ZN"):
            continue
        if rn in LIGRES:
            Q.append(pos(l))
        elif rn not in SKIP:
            P.append((pos(l), (l[0:5].strip(), rn)))
    p = b = 0
    for q in Q:
        hit = False
        for pp, key in P:
            if math.dist(pp, q) < 0.40:
                p += 1
                hit = True
                res.add(key)
        if hit:
            b += 1
    pairs.append(p)
    buried.append(b)
    nresl.append(len(res))
    nlig = len(Q)
    i += 2 + n + 1

if not pairs:
    sys.exit("no frames")


def ms(v):
    m = sum(v) / len(v)
    sd = (sum((x - m) ** 2 for x in v) / len(v)) ** 0.5
    return m, sd


mp, sp = ms(pairs)
mb, sb = ms(buried)
mr, sr = ms(nresl)
print("%s 帧数 %d 配体重原子 %d" % (path.split("/")[-1], len(pairs), nlig))
print("  接触对 %.1f ± %.1f（%.0f 至 %.0f）  埋藏 %.1f ± %.1f of %d（%.0f 至 %.0f）  接触残基 %.1f ± %.1f"
      % (mp, sp, min(pairs), max(pairs), mb, sb, nlig, min(buried), max(buried), mr, sr))

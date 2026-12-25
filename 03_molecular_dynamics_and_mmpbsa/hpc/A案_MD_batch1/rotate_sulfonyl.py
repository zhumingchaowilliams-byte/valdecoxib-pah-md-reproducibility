#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""rotate_sulfonyl.py —— 绕 S–C(芳基) 轴旋转 SO2CH3，把磺酰氧转到 Zn 排斥壁之外

为什么不用最小化去推
--------------------
起始位姿里 O1 距 Zn 仅 2.408 A，落在 2.6 A 的壁内。若直接最小化，壁的排斥力
（约 7700 kJ/mol/nm）无处可去，会把 Zn-His 整体推开 1.3 A（实测），金属位点被毁。
改为先在几何上把 O1/O2 转到壁外，之后全程没有大受力。

旋转组：O1、O2、C18(甲基) 及其三个氢；轴：S1->C15(芳基碳)。
"""
import math
import sys

gro, out = sys.argv[1], sys.argv[2]
deg = float(sys.argv[3]) if len(sys.argv) > 3 else 90.0

S1, C15, ZN = 4094, 4091, 4073
O1, O2, C18 = 4095, 4096, 4097
ROT = [4095, 4096, 4097, 4110, 4111, 4112]

L = open(gro).read().splitlines()
n = int(L[1])
atoms = L[2:2 + n]
box = L[2 + n]


def xyz(i):
    l = atoms[i - 1]
    return [float(l[20 + 8 * k:28 + 8 * k]) for k in range(3)]


def d(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def sub(a, b):
    return [a[k] - b[k] for k in range(3)]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def unit(a):
    m = math.sqrt(dot(a, a))
    return [a[k] / m for k in range(3)]


def rotate_point(p, origin, axis, ang):
    v = sub(p, origin)
    k = unit(axis)
    c, s = math.cos(ang), math.sin(ang)
    kv = cross(k, v)
    kd = dot(k, v)
    return [origin[i] + v[i] * c + kv[i] * s + k[i] * kd * (1.0 - c) for i in range(3)]


zpos = xyz(ZN)
axis = sub(xyz(C15), xyz(S1))
origin = xyz(S1)

old = {i: xyz(i) for i in ROT}
ang = math.radians(deg)
new = {i: rotate_point(old[i], origin, axis, ang) for i in ROT}

prot_heavy = [i for i in range(1, 4073)
              if atoms[i - 1][10:15].strip()[:1] not in ("H",)]
clash = []
for i in ROT[:3]:
    for pi in prot_heavy:
        dd = d(new[i], xyz(pi))
        if dd < 0.25:
            clash.append((i, pi, dd))

print("旋转 %.0f 度" % deg)
print("  Zn-O1 %.2f A, Zn-O2 %.2f A, Zn-CH3 %.2f A"
      % (d(new[O1], zpos) * 10, d(new[O2], zpos) * 10, d(new[C18], zpos) * 10))
print("  配体-蛋白重原子 <2.5 A 碰撞：%d 对" % len(clash))
for i, pi, dd in clash[:6]:
    print("    %d(%s) - %d(%s) %.2f A"
          % (i, atoms[i - 1][10:15].strip(), pi,
             atoms[pi - 1][0:10].strip(), dd * 10))

if len(clash) == 0:
    for i, p in new.items():
        atoms[i - 1] = atoms[i - 1][:20] + "".join("%8.3f" % v for v in p)
    with open(out, "w") as fh:
        fh.write("CA12 complex: protein + ETO + Zn (protein_zn, sulfonyl rot %+.0f deg)\n" % deg)
        fh.write("%d\n" % n)
        fh.write("\n".join(atoms) + "\n")
        fh.write(box + "\n")
    print("  已写出 %s" % out)
else:
    print("  有碰撞，未写出")

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""prep_protein.py —— 2AW1 受体准备

1. 只保留 A 链蛋白原子与催化 Zn2+，丢弃 HGB（羟汞苯甲酸，相位用）、甘油与水
2. 三个配位组氨酸按配位氮手动指定质子化态：
     His94  NE2 配位 -> HID（氢在 ND1）
     His96  NE2 配位 -> HID
     His119 ND1 配位 -> HIE（氢在 NE2）
   目的是防止 pdb2gmx 在配位氮上加氢，把 Zn2+ 顶开
3. 输出 protein.pdb（重原子，pdb2gmx 用 -ignh 重建其余氢）
"""
import sys


def main(src, dst):
    keep_zn, prot = [], []
    for line in open(src, encoding="utf-8", errors="replace"):
        if line.startswith("ATOM") and line[21] == "A":
            prot.append(line)
        elif line.startswith("HETATM"):
            res = line[17:20].strip()
            if res in ("ZN", "ZN2") and line[21] == "A":
                keep_zn.append(line)
    # 质子化态
    out = []
    for line in prot:
        if line[17:20].strip() == "HIS":
            ri = int(line[22:26])
            if ri in (94, 96):
                line = line[:17] + "HID" + line[20:]
            elif ri == 119:
                line = line[:17] + "HIE" + line[20:]
        out.append(line)
    out.extend(keep_zn)
    out.append("END\n")
    with open(dst, "w", encoding="utf-8") as fh:
        fh.writelines(out)
    print("蛋白原子 %d，Zn %d，写出 %s" % (len(prot), len(keep_zn), dst))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

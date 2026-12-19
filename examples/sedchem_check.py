#!/usr/bin/env python3
"""用真实 sedchem 数据校验适配器。

用法:
    python3 examples/sedchem_check.py /path/to/sediment_long.parquet

做两件事：
1. 统计样品与 species，检查 long 行到样品组成的转换；
2. 用 Taylor & McLennan (1985) 上地壳值复算 Fe-Mn 双富集比例，
   与 sedchem README 公布的 101/2,052 = 4.9% [2.1%, 9.5%] 对照。
"""
from __future__ import annotations

import sys
from collections import Counter

from sedmix import load_sedchem

# 上地壳丰度，wt%（Taylor & McLennan 1985）
CRUST = {"Al": 8.04, "Fe": 3.50, "Mn": 0.06}


def main(path: str) -> int:
    samples = load_sedchem(path)
    print(f"样品数：{len(samples)}")

    species = Counter(a for s in samples for a in s["composition"])
    print("最常见的 species：", ", ".join(f"{k}({v})" for k, v in species.most_common(8)))

    eligible = both = 0
    for s in samples:
        c = s["composition"]
        if not all(e in c for e in ("Al", "Fe", "Mn")):
            continue
        eligible += 1
        ef_fe = (c["Fe"] / c["Al"]) / (CRUST["Fe"] / CRUST["Al"])
        ef_mn = (c["Mn"] / c["Al"]) / (CRUST["Mn"] / CRUST["Al"])
        if ef_fe > 3 and ef_mn > 3:
            both += 1

    if eligible:
        print(f"同时有 Al/Fe/Mn 的样品：{eligible}")
        print(f"Fe、Mn 均富集（EF > 3）：{both}（{both / eligible:.1%}）")
        print("sedchem README：101/2,052 = 4.9%，数据集聚类区间 [2.1%, 9.5%]")
    else:
        print("没有同时含 Al/Fe/Mn 的样品：检查列名或单位")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    raise SystemExit(main(sys.argv[1]))

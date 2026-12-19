"""与其它仓库的适配器。

sedchem → sedmix：把 long 格式的地球化学行转成样品组成。

- 行级转换（``sedchem_samples``）不需要任何额外依赖；
- parquet 读取（``load_sedchem``）需要 pandas，未安装时给出明确错误。
"""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import numpy as np

from .core import EndMember


def sedchem_samples(rows, *, id_columns=("doi", "depth_m"),
                    species_column="species", value_column="value",
                    meta_columns=("lat", "lon")) -> list[dict]:
    """把 sedchem 的 long 行转成 ``[{"id", "composition", "meta"}]``。

    同一 (样品, species) 出现多次时取平均；空值被跳过。
    """
    required = set(id_columns) | {species_column, value_column} | set(meta_columns)
    grouped: dict[str, dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))
    meta: dict[str, dict] = {}

    for i, row in enumerate(rows):
        missing = required - set(row)
        if missing:
            raise ValueError(f"第 {i} 行缺少列：{sorted(missing)}")
        sid = "|".join(str(row[c]) for c in id_columns)
        value = row[value_column]
        if value is None or (isinstance(value, float) and np.isnan(value)):
            continue
        grouped[sid][str(row[species_column])].append(float(value))
        meta.setdefault(sid, {c: row[c] for c in meta_columns})

    out = []
    for sid, species in grouped.items():
        out.append({
            "id": sid,
            "composition": {k: float(np.mean(v)) for k, v in species.items()},
            "meta": meta.get(sid, {}),
        })
    return out


def load_sedchem(path: str | Path) -> list[dict]:
    """读取 sedchem 的 parquet；需要 pandas。"""
    try:
        import pandas as pd  # 可选依赖
    except ImportError as e:  # pragma: no cover - 取决于环境
        raise ImportError(
            "读取 parquet 需要 pandas；也可以先用 sedchem_samples() 处理行。"
        ) from e
    df = pd.read_parquet(path)
    return sedchem_samples(df.to_dict("records"))


def endmember_from_samples(samples: list[dict], name: str,
                           analytes: list[str] | None = None) -> EndMember:
    """用一组样品的中位数组成一个端元（稳健于离群值）。"""
    if not samples:
        raise ValueError("样本为空")
    if analytes is None:
        analytes = sorted({a for s in samples for a in s["composition"]})
    comp = {}
    for a in analytes:
        vals = [s["composition"][a] for s in samples if a in s["composition"]]
        if vals:
            comp[a] = float(np.median(vals))
    if not comp:
        raise ValueError("没有任何共同分析项")
    return EndMember(name, comp)

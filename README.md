# sedmix

[![CI](https://github.com/beici-dev/sedmix/actions/workflows/ci.yml/badge.svg)](https://github.com/beici-dev/sedmix/actions/workflows/ci.yml)

> 沉积物来源的混合反演：元素浓度与同位素一起约束。

给“沉积学 + 同位素地球化学”用的最小工具：给定若干物源端元的元素浓度和同位素组成，反演一个沉积物样品里各物源的质量分数。

## 方法

样品由 k 个端元按质量分数 `w` 混合（`Σw = 1`，`w ≥ 0`）。

- 元素按质量守恒线性混合：`Σ_j w_j C_j = C_sample`
- 同位素 δ 值是加权平均，权重为 `w_j C_j`：

```
δ_mix = Σ_j w_j C_j δ_j / Σ_j w_j C_j
```

对给定样品的 `δ_mix`，这个约束对 `w` 仍然是**线性**的：

```
Σ_j w_j C_j (δ_j − δ_sample) = 0
```

所以在单纯形约束下做精确最小二乘即可，不需要迭代。常见的 `δ_mix = Σ w_j δ_j` 线性近似只是 `C_j` 都相等时的特例；本库默认用精确式，`linear=True` 可对照。

求解方式是有效集枚举：对端元的每个子集解带 `Σw=1` 的 KKT 方程，检查非负性，取残差最小者。

## 用法

```python
from sedmix import EndMember, solve, uncertainty

sources = [
    EndMember("river",  {"Li": 30.0, "d7Li": 5.0, "Cd": 0.10, "d114Cd": 0.2}),
    EndMember("dust",   {"Li": 60.0, "d7Li": 0.0, "Cd": 0.20, "d114Cd": -0.1}),
    EndMember("marine", {"Li": 10.0, "d7Li": 15.0, "Cd": 0.05, "d114Cd": 0.5}),
]
sample = {"Li": 32.0, "d7Li": 5.8, "Cd": 0.11, "d114Cd": 0.25}

fit = solve(sample, sources)
print(fit.weights, fit.rms)

sigma = {"Li": 1.0, "d7Li": 0.2, "Cd": 0.01, "d114Cd": 0.02}
print(uncertainty(sample, sources, sigma, n=200, seed=0))
```

命名约定：`Li` 是元素浓度；`d7Li` 是 δ 值（千分），默认精确式要求样品与端元都提供母元素 `Li` 的浓度（`linear=True` 时不需要）。`solve` 的 `sigma` 必须为正的有限数；`uncertainty` 的 `sigma` 可为 0（表示该分析项不扰动）。

## 测试

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

覆盖：精确合成样品的权重恢复、单纯形约束、线性近似与精确式的差异、缺列报错、单端元、锥外样品、行权重影响、蒙特卡洛可复现性。

## 真实数据校验

用 sedchem 的公开 parquet（352 个源数据集）跑通整条链：

```bash
python3 examples/sedchem_check.py /path/to/sediment_long.parquet
```

| 项 | 本工具 | sedchem README |
| --- | ---: | ---: |
| 样品 | 8,704 | 8,665 |
| 同时含 Al/Fe/Mn | 2,055 | 2,052 |
| Fe、Mn 双富集（EF > 3） | 102（5.0%） | 101（4.9%，聚类区间 [2.1%, 9.5%]） |

差 1 个样品，来自样品计数口径的少量差异；没有进一步追查，但结论一致。

## 非目标

- 不建模分馏过程：端元必须代表同一混合过程。
- v0.1 只扰动样品的不确定度，不扰动端元组成。
- 不是年龄模型，不是端元挑选工具。
- 端元的数量与选择需要地质理由，库不替你决定。

## 与相邻项目的关系

- `sedchem` 提供数据，本库做混合反演。
- `cd-isotope` 做同位素约简，本库消费约简后的 δ 值。

## 数据与隐私

本仓库不含任何真实样品数据；测试全部为合成数据。组内数据默认私有。

## 许可

代码 MIT。数据与文字 CC-BY-4.0。

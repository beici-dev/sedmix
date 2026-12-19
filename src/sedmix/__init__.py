"""sedmix：沉积物来源的混合反演。

样品由 k 个端元按质量分数 w 混合（Σw = 1，w ≥ 0）：

- 元素浓度按质量守恒线性混合：
      Σ_j w_j C_j = C_sample
- 同位素 δ 值（千分）的混合是加权平均，权重为 w_j C_j：
      δ_mix = Σ_j w_j C_j δ_j / Σ_j w_j C_j
  对给定样品的 δ_mix，约束对 w 仍是线性的：
      Σ_j w_j C_j (δ_j − δ_sample) = 0
"""
from .core import EndMember, Fit, parse_analyte, solve, uncertainty
from .adapters import endmember_from_samples, load_sedchem, sedchem_samples

__all__ = ["EndMember", "Fit", "parse_analyte", "solve", "uncertainty",
           "sedchem_samples", "load_sedchem", "endmember_from_samples"]
__version__ = "0.1.0"

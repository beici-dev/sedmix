"""混合反演的核心实现。"""
from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np

_ISO = re.compile(r"^d(\d+)([A-Z][a-z]?)$")


def parse_analyte(name: str) -> tuple[str, int | None, str]:
    """``'Li'`` → ``('element', None, 'Li')``；``'d7Li'`` → ``('isotope', 7, 'Li')``。"""
    m = _ISO.match(name)
    if m:
        return ("isotope", int(m.group(1)), m.group(2))
    return ("element", None, name)


@dataclass(frozen=True)
class EndMember:
    """一个物源端元：元素浓度为 ppm/wt%，同位素为 δ（千分）。"""

    name: str
    composition: dict[str, float]


@dataclass
class Fit:
    """一次反演的结果。"""

    weights: dict[str, float]
    predicted: dict[str, float]
    rms: float
    rows: int

    @property
    def dominant(self) -> str:
        return max(self.weights, key=self.weights.get)


def _build(sample: dict[str, float], sources: list[EndMember],
           linear: bool) -> tuple[list[str], np.ndarray, np.ndarray]:
    missing = {a: [s.name for s in sources if a not in s.composition]
               for a in sample if any(a not in s.composition for s in sources)}
    if missing:
        raise ValueError(f"端元缺少分析项：{missing}")

    A: list[list[float]] = []
    b: list[float] = []
    used: list[str] = []
    for a in sample:
        kind, _, element = parse_analyte(a)
        if kind == "element":
            A.append([s.composition[a] for s in sources])
            b.append(sample[a])
            used.append(a)
            continue

        d = [s.composition[a] for s in sources]
        if linear:
            A.append(list(d))
            b.append(sample[a])
        else:
            # 精确式需要母元素浓度作为权重
            if element not in sample or any(element not in s.composition for s in sources):
                raise ValueError(f"{a} 需要母元素 {element} 的浓度")
            C = [s.composition[element] for s in sources]
            A.append([c * (dj - sample[a]) for c, dj in zip(C, d)])
            b.append(0.0)
        used.append(a)

    if not used:
        raise ValueError("没有可用的分析项")
    return used, np.array(A, float), np.array(b, float)


def _weights(A: np.ndarray, b: np.ndarray, sigma: dict[str, float] | None,
             analytes: list[str]) -> np.ndarray:
    """每行的权重：给了 sigma 用 1/sigma，否则按行范数归一。"""
    if sigma:
        bad = {a: s for a, s in sigma.items() if not np.isfinite(s) or s <= 0}
        if bad:
            raise ValueError(f"sigma 必须为正的有限数：{bad}")
    w = []
    for i, a in enumerate(analytes):
        if sigma and a in sigma:
            w.append(1.0 / sigma[a])
        else:
            norm = float(np.linalg.norm(A[i]))
            w.append(1.0 / norm if norm > 1e-12 else 0.0)
    return np.array(w)


def _simplex_ls(A: np.ndarray, b: np.ndarray, max_sources: int = 12) -> np.ndarray:
    """枚举有效集：在 Σw=1、w≥0 上精确求最小二乘。"""
    k = A.shape[1]
    if k > max_sources:
        raise ValueError(f"端元数 {k} 超过上限 {max_sources}")
    best: tuple[float, np.ndarray] | None = None
    for mask in range(1, 1 << k):
        idx = [i for i in range(k) if mask >> i & 1]
        m = len(idx)
        As = A[:, idx]
        M = np.zeros((m + 1, m + 1))
        rhs = np.zeros(m + 1)
        M[:m, :m] = As.T @ As
        M[:m, m] = 1.0
        M[m, :m] = 1.0
        rhs[:m] = As.T @ b
        rhs[m] = 1.0
        try:
            sol = np.linalg.solve(M, rhs)
        except np.linalg.LinAlgError:
            continue
        w = sol[:m]
        if (w < -1e-10).any():
            continue
        w = np.clip(w, 0.0, None)
        w = w / w.sum() if w.sum() > 0 else w
        resid = float(np.linalg.norm(As @ w - b))
        if best is None or resid < best[0] - 1e-12:
            full = np.zeros(k)
            full[idx] = w
            best = (resid, full)
    if best is None:
        raise ValueError("没有可行解：检查端元是否线性相关")
    return best[1]


def _predict(w: np.ndarray, sources: list[EndMember], analytes: list[str],
             linear: bool) -> dict[str, float]:
    out: dict[str, float] = {}
    for a in analytes:
        kind, _, element = parse_analyte(a)
        if kind == "element":
            out[a] = float(sum(wj * s.composition[a] for wj, s in zip(w, sources)))
        else:
            d = np.array([s.composition[a] for s in sources])
            if linear:
                out[a] = float(sum(wj * dj for wj, dj in zip(w, d)))
            else:
                C = np.array([s.composition[element] for s in sources])
                den = sum(wj * cj for wj, cj in zip(w, C))
                if den <= 0:
                    raise ValueError(f"{a} 的母元素 {element} 混合浓度为零，无法计算同位素比值")
                out[a] = float(sum(wj * cj * dj for wj, cj, dj in zip(w, C, d)) / den)
    return out


def solve(sample: dict[str, float], sources: list[EndMember],
          sigma: dict[str, float] | None = None,
          linear: bool = False) -> Fit:
    """在单纯形上反演端元比例。

    ``linear=True`` 使用常见的线性近似（δ_mix = Σ w_j δ_j），
    ``False``（默认）使用质量守恒的精确形式。
    """
    if not sources:
        raise ValueError("至少需要一个端元")
    analytes, A, b = _build(sample, sources, linear)
    w_row = _weights(A, b, sigma, analytes)
    keep = w_row > 0
    A_w = A[keep] * w_row[keep, None]
    b_w = b[keep] * w_row[keep]

    w = _simplex_ls(A_w, b_w)
    resid = A_w @ w - b_w
    rms = float(np.sqrt(np.mean(resid ** 2))) if len(resid) else float("nan")

    return Fit(
        weights={s.name: float(wj) for s, wj in zip(sources, w)},
        predicted=_predict(w, sources, analytes, linear),
        rms=rms,
        rows=int(keep.sum()),
    )


def uncertainty(sample: dict[str, float], sources: list[EndMember],
                sigma: dict[str, float], n: int = 200, seed: int = 0,
                linear: bool = False) -> dict[str, dict[str, float]]:
    """按样品分析不确定度做蒙特卡洛，返回每个端元权重 16/50/84 分位。

    v0.1 只扰动样品，不扰动端元组成。``sigma`` 为各分析项的标准差（可为 0）。
    """
    if n < 1:
        raise ValueError("n 必须 ≥ 1")
    bad = {a: s for a, s in sigma.items() if not np.isfinite(s) or s < 0}
    if bad:
        raise ValueError(f"sigma 必须为非负的有限数：{bad}")
    rng = np.random.default_rng(seed)
    collected: dict[str, list[float]] = {s.name: [] for s in sources}
    for _ in range(n):
        perturbed = {k: v + rng.normal(0.0, sigma.get(k, 0.0)) for k, v in sample.items()}
        try:
            fit = solve(perturbed, sources, linear=linear)
        except ValueError:
            continue
        for name, w in fit.weights.items():
            collected[name].append(w)
    out = {}
    for name, vals in collected.items():
        if vals:
            out[name] = {
                "p16": float(np.percentile(vals, 16)),
                "p50": float(np.percentile(vals, 50)),
                "p84": float(np.percentile(vals, 84)),
            }
        else:
            out[name] = {"p16": float("nan"), "p50": float("nan"), "p84": float("nan")}
    return out

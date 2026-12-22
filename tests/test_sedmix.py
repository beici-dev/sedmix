"""sedmix 的行为测试。"""
from __future__ import annotations

import unittest

import numpy as np

from sedmix import (
    EndMember, endmember_from_samples, load_sedchem, parse_analyte,
    sedchem_samples, solve, uncertainty,
)

SOURCES = [
    EndMember("river", {"Li": 30.0, "d7Li": 5.0, "Cd": 0.10, "d114Cd": 0.2}),
    EndMember("dust", {"Li": 60.0, "d7Li": 0.0, "Cd": 0.20, "d114Cd": -0.1}),
    EndMember("marine", {"Li": 10.0, "d7Li": 15.0, "Cd": 0.05, "d114Cd": 0.5}),
]


def exact_mix(sources: list[EndMember], w: np.ndarray) -> dict[str, float]:
    """按核心模块文档的公式构造一个精确混合样品。"""
    analytes = list(sources[0].composition)
    sample: dict[str, float] = {}
    for a in analytes:
        kind, _, element = parse_analyte(a)
        if kind == "element":
            sample[a] = float(sum(wj * s.composition[a] for wj, s in zip(w, sources)))
    for a in analytes:
        kind, _, element = parse_analyte(a)
        if kind == "isotope":
            num = sum(wj * s.composition[element] * s.composition[a]
                      for wj, s in zip(w, sources))
            den = sum(wj * s.composition[element] for wj, s in zip(w, sources))
            sample[a] = float(num / den)
    return sample


class ParseTest(unittest.TestCase):
    def test_parse(self):
        self.assertEqual(parse_analyte("Li"), ("element", None, "Li"))
        self.assertEqual(parse_analyte("d7Li"), ("isotope", 7, "Li"))
        self.assertEqual(parse_analyte("d114Cd"), ("isotope", 114, "Cd"))


class SolveTest(unittest.TestCase):
    def test_recovers_weights(self):
        w = np.array([0.5, 0.3, 0.2])
        fit = solve(exact_mix(SOURCES, w), SOURCES)
        for s, truth in zip(SOURCES, w):
            self.assertAlmostEqual(fit.weights[s.name], truth, places=6)
        self.assertLess(fit.rms, 1e-9)

    def test_weights_are_simplex(self):
        fit = solve({"Li": 32.0, "d7Li": 5.8, "Cd": 0.11, "d114Cd": 0.25}, SOURCES)
        vals = list(fit.weights.values())
        self.assertAlmostEqual(sum(vals), 1.0)
        self.assertTrue(all(v >= 0 for v in vals))

    def test_linear_approximation_differs(self):
        sources = [
            EndMember("a", {"X": 10.0, "d1X": -100.0}),
            EndMember("b", {"X": 100.0, "d1X": 200.0}),
        ]
        sample = exact_mix(sources, np.array([0.5, 0.5]))
        exact = solve(sample, sources)
        lin = solve(sample, sources, linear=True)
        self.assertGreater(abs(exact.weights["a"] - lin.weights["a"]), 1e-3)

    def test_missing_analyte_raises(self):
        with self.assertRaises(ValueError):
            solve({"Li": 10.0, "d7Li": 1.0}, SOURCES[:1] + [EndMember("x", {"Li": 5.0})])

    def test_single_source(self):
        fit = solve({"Li": 10.0}, [EndMember("only", {"Li": 10.0})])
        self.assertEqual(fit.weights["only"], 1.0)

    def test_outside_cone_still_valid(self):
        fit = solve({"Li": 1e9, "d7Li": 1e9, "Cd": 1e9, "d114Cd": 1e9}, SOURCES)
        self.assertAlmostEqual(sum(fit.weights.values()), 1.0)
        self.assertTrue(all(v >= 0 for v in fit.weights.values()))

    def test_sigma_changes_result(self):
        # 有噪声时，给某一行极高权重会改变解
        w = np.array([0.5, 0.3, 0.2])
        sample = exact_mix(SOURCES, w)
        sample["Li"] += 8.0
        a = solve(sample, SOURCES)
        b = solve(sample, SOURCES, sigma={"Li": 1e-9})
        self.assertNotEqual(a.weights, b.weights)

    def test_invalid_sigma_raises(self):
        sample = exact_mix(SOURCES, np.array([0.5, 0.3, 0.2]))
        for s in (0.0, -1.0, float("nan")):
            with self.assertRaises(ValueError):
                solve(sample, SOURCES, sigma={"Li": s})

    def test_zero_concentration_isotope_raises(self):
        sources = [EndMember("a", {"Li": 0.0, "d7Li": 1.0})]
        with self.assertRaises(ValueError):
            solve({"Li": 0.0, "d7Li": 1.0}, sources)

    def test_linear_mode_does_not_require_parent_concentration(self):
        sources = [EndMember("a", {"d7Li": 5.0}), EndMember("b", {"d7Li": 15.0})]
        fit = solve({"d7Li": 8.0}, sources, linear=True)
        self.assertAlmostEqual(fit.weights["a"], 0.7)
        self.assertAlmostEqual(fit.weights["b"], 0.3)


class UncertaintyTest(unittest.TestCase):
    def test_zero_sigma_is_exact(self):
        w = np.array([0.5, 0.3, 0.2])
        sample = exact_mix(SOURCES, w)
        out = uncertainty(sample, SOURCES, {a: 0.0 for a in sample}, n=5, seed=1)
        for s, truth in zip(SOURCES, w):
            self.assertAlmostEqual(out[s.name]["p50"], truth, places=6)

    def test_seeded_reproducible(self):
        sample = exact_mix(SOURCES, np.array([0.5, 0.3, 0.2]))
        sigma = {"Li": 1.0, "d7Li": 0.2, "Cd": 0.01, "d114Cd": 0.02}
        self.assertEqual(uncertainty(sample, SOURCES, sigma, n=10, seed=7),
                         uncertainty(sample, SOURCES, sigma, n=10, seed=7))

    def test_invalid_arguments(self):
        sample = exact_mix(SOURCES, np.array([0.5, 0.3, 0.2]))
        with self.assertRaises(ValueError):
            uncertainty(sample, SOURCES, {}, n=0)
        with self.assertRaises(ValueError):
            uncertainty(sample, SOURCES, {"Li": -1.0}, n=2)


class AdapterTest(unittest.TestCase):
    ROWS = [
        {"doi": "10.1/a", "depth_m": 0.0, "species": "Li", "value": 10.0, "lat": 1.0, "lon": 2.0},
        {"doi": "10.1/a", "depth_m": 0.0, "species": "Cd", "value": 0.1, "lat": 1.0, "lon": 2.0},
        {"doi": "10.1/a", "depth_m": 0.0, "species": "Li", "value": 14.0, "lat": 1.0, "lon": 2.0},
        {"doi": "10.1/a", "depth_m": 5.0, "species": "Li", "value": 20.0, "lat": 1.0, "lon": 2.0},
    ]

    def test_groups_by_id_and_averages_duplicates(self):
        samples = sedchem_samples(self.ROWS)
        self.assertEqual(len(samples), 2)
        first = {s["id"]: s for s in samples}["10.1/a|0.0"]
        self.assertAlmostEqual(first["composition"]["Li"], 12.0)
        self.assertAlmostEqual(first["composition"]["Cd"], 0.1)
        self.assertEqual(first["meta"], {"lat": 1.0, "lon": 2.0})

    def test_missing_column_raises(self):
        with self.assertRaises(ValueError):
            sedchem_samples([{"doi": "x", "species": "Li", "value": 1.0}])

    def test_nan_values_skipped(self):
        rows = [
            {"doi": "x", "depth_m": 0, "species": "Li", "value": float("nan"), "lat": 0, "lon": 0},
            {"doi": "x", "depth_m": 0, "species": "Cd", "value": 0.2, "lat": 0, "lon": 0},
        ]
        samples = sedchem_samples(rows)
        self.assertNotIn("Li", samples[0]["composition"])
        self.assertIn("Cd", samples[0]["composition"])

    def test_endmember_median(self):
        samples = [
            {"id": "a", "composition": {"Li": 1.0}, "meta": {}},
            {"id": "b", "composition": {"Li": 3.0}, "meta": {}},
            {"id": "c", "composition": {"Li": 100.0}, "meta": {}},
        ]
        em = endmember_from_samples(samples, "src")
        self.assertEqual(em.name, "src")
        self.assertEqual(em.composition["Li"], 3.0)

    def test_load_sedchem_without_pandas(self):
        try:
            import pandas  # noqa: F401
        except ImportError:
            with self.assertRaises(ImportError):
                load_sedchem("nope.parquet")
        else:  # pragma: no cover
            self.skipTest("pandas 已安装")


if __name__ == "__main__":
    unittest.main()

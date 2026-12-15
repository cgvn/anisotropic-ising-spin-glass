import pathlib
import sys
import unittest

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from ising_rg import (
    MAX_HISTOGRAMS,
    MAX_SAMPLES,
    bond_move,
    decimate,
    initial_binary_distribution,
    nishimori_coupling,
    nishimori_probability,
    pxy_transform,
    pz_transform,
)
from ising_rg import classify_phase_sink


class BondTransformTests(unittest.TestCase):
    def test_parallel_bond_move_adds_interactions(self):
        np.testing.assert_allclose(
            bond_move([0.3, -0.5], [0.2, 0.5]), [0.5, 0.0]
        )

    def test_bond_transforms_reject_non_finite_interactions(self):
        with self.assertRaisesRegex(ValueError, "finite"):
            bond_move([np.inf], [1.0])
        with self.assertRaisesRegex(ValueError, "finite"):
            decimate([1.0], [np.nan])

    def test_series_decimation_formula_and_sign(self):
        result = decimate([0.0, 0.7, 0.7], [1.2, 0.7, -0.7])
        self.assertAlmostEqual(result[0], 0.0)
        self.assertAlmostEqual(result[1], 0.5 * np.log(np.cosh(1.4)))
        self.assertAlmostEqual(result[2], -result[1])

    def test_series_decimation_is_stable_for_large_interactions(self):
        result = decimate([1000.0, 1000.0], [1000.0, -1000.0])
        self.assertTrue(np.all(np.isfinite(result)))
        expected = 1000.0 - 0.5 * np.log(2.0)
        np.testing.assert_allclose(result, [expected, -expected])

    def test_series_decimation_preserves_tiny_effective_couplings(self):
        small = 1e-12
        result = decimate(
            [small, small, 0.0, small], [0.7, -0.7, 0.7, 1000.0]
        )
        expected = np.array(
            [
                np.arctanh(np.tanh(small) * np.tanh(0.7)),
                -np.arctanh(np.tanh(small) * np.tanh(0.7)),
                0.0,
                small,
            ]
        )
        np.testing.assert_allclose(result, expected, rtol=1e-12, atol=0.0)
        scalar_result = decimate(small, 0.7)
        self.assertAlmostEqual(
            float(scalar_result),
            float(np.arctanh(np.tanh(small) * np.tanh(0.7))),
            delta=1e-24,
        )


class InitialDistributionTests(unittest.TestCase):
    def test_binary_distribution_endpoints(self):
        for probability, expected in ((0.0, 2.5), (1.0, -2.5)):
            with self.subTest(probability=probability):
                samples = initial_binary_distribution(
                    2.5, probability, sample_size=20, rng=np.random.default_rng(7)
                )
                np.testing.assert_array_equal(samples, expected)

    def test_binary_distribution_is_reproducible_for_a_fixed_seed(self):
        first = initial_binary_distribution(
            1.4, 0.27, sample_size=100, rng=np.random.default_rng(190)
        )
        second = initial_binary_distribution(
            1.4, 0.27, sample_size=100, rng=np.random.default_rng(190)
        )
        np.testing.assert_array_equal(first, second)

    def test_binary_distribution_uses_nearest_representable_negative_weight(self):
        samples = initial_binary_distribution(
            1.4, 0.273, sample_size=100, rng=np.random.default_rng(190)
        )
        self.assertEqual(np.count_nonzero(samples < 0.0), 27)

    def test_binary_distribution_rejects_invalid_probability(self):
        for probability in (-0.1, 1.1):
            with self.subTest(probability=probability):
                with self.assertRaisesRegex(ValueError, "probability"):
                    initial_binary_distribution(
                        1.0,
                        probability,
                        sample_size=4,
                        rng=np.random.default_rng(1),
                    )

    def test_sample_count_is_capped_at_experimental_limit(self):
        with self.assertRaisesRegex(ValueError, "sample_size"):
            initial_binary_distribution(
                1.0,
                0.2,
                sample_size=MAX_SAMPLES + 1,
                rng=np.random.default_rng(1),
            )

    def test_one_million_empirical_samples_are_supported(self):
        samples = initial_binary_distribution(
            1.0,
            0.2,
            sample_size=1_000_000,
            rng=np.random.default_rng(1),
        )
        self.assertEqual(samples.size, 1_000_000)


class NishimoriTests(unittest.TestCase):
    def test_nishimori_helpers_round_trip_both_branches(self):
        for branch in ("plus", "minus"):
            for coupling in (-2.0, -0.3, 0.0, 0.8, 2.0):
                with self.subTest(branch=branch, coupling=coupling):
                    probability = nishimori_probability(coupling, branch=branch)
                    actual = nishimori_coupling(probability, branch=branch)
                    self.assertAlmostEqual(actual, coupling)

    def test_nishimori_branches_are_complements(self):
        self.assertAlmostEqual(
            nishimori_probability(0.8, branch="plus")
            + nishimori_probability(0.8, branch="minus"),
            1.0,
        )


class HierarchicalTransformTests(unittest.TestCase):
    def test_pxy_transform_runs_and_is_reproducible(self):
        pxy = np.full(8, 0.4)
        pz = np.full(8, 0.2)
        first = pxy_transform(
            pxy, pz, sample_size=32, rng=np.random.default_rng(12)
        )
        second = pxy_transform(
            pxy, pz, sample_size=32, rng=np.random.default_rng(12)
        )
        self.assertEqual(first.shape, (32,))
        self.assertTrue(np.all(np.isfinite(first)))
        np.testing.assert_array_equal(first, second)

    def test_pxy_transform_matches_the_documented_operation_sequence(self):
        x, z = 0.4, 0.2
        p1 = 2.0 * x
        p2 = 2.0 * z
        p3 = decimate(p1, p1)
        p4 = decimate(p2, p1)
        p5 = decimate(x, x)
        p6 = decimate(p3, p1)
        p7 = decimate(p4, p2)
        p8 = decimate(p5, x)
        p9 = p6 + p7
        p10 = 2.0 * p7
        p11 = p9 + p10
        expected = p11 + p8
        actual = pxy_transform(
            np.full(4, x),
            np.full(4, z),
            sample_size=16,
            rng=np.random.default_rng(38),
        )
        np.testing.assert_allclose(actual, expected)

    def test_pz_and_pxy_graphs_reduce_identically_at_isotropy(self):
        interactions = np.full(8, 0.73)
        pxy_result = pxy_transform(
            interactions, interactions, sample_size=16, rng=np.random.default_rng(8)
        )
        pz_result = pz_transform(
            interactions, interactions, sample_size=16, rng=np.random.default_rng(8)
        )
        np.testing.assert_allclose(pxy_result, pz_result)

    def test_pz_transform_returns_requested_sample_count(self):
        result = pz_transform(
            np.full(4, 0.6),
            np.full(4, 0.2),
            sample_size=10,
            rng=np.random.default_rng(4),
        )
        self.assertEqual(result.shape, (10,))
        self.assertTrue(np.all(np.isfinite(result)))


class PhaseSinkTests(unittest.TestCase):
    def test_phase_sink_table_signatures(self):
        large_positive = np.full(100, 1e5)
        large_negative = np.full(100, -1e5)
        zero = np.zeros(100)
        cases = (
            (large_positive, large_positive, "ferromagnetic"),
            (large_negative, large_negative, "antiferromagnetic"),
            (large_negative, large_positive, "columnar"),
            (large_positive, large_negative, "layered"),
            (
                np.concatenate((large_positive, large_negative)),
                np.concatenate((large_positive, large_negative)),
                "spin_glass",
            ),
            (zero, zero, "paramagnetic"),
        )
        for pxy, pz, expected in cases:
            with self.subTest(expected=expected):
                self.assertEqual(classify_phase_sink(pxy, pz), expected)

    def test_intermediate_flow_is_not_forced_into_a_phase(self):
        self.assertIsNone(
            classify_phase_sink(np.array([0.1, -0.1]), np.array([0.1, -0.1]))
        )


if __name__ == "__main__":
    unittest.main()

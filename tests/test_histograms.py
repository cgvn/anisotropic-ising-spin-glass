import pathlib
import sys
import unittest

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from ising_rg import (
    WeightedHistogram,
    bin_signed_histogram,
    bond_move,
    decimate,
    flow_to_sink,
    histogram_convolution,
    initial_binary_histogram,
    pxy_histogram_transform,
    pz_histogram_transform,
)


class WeightedHistogramTests(unittest.TestCase):
    def test_histogram_combines_duplicate_values_and_normalizes_weights(self):
        histogram = WeightedHistogram([1.0, -1.0, 1.0], [1.0, 2.0, 1.0])
        np.testing.assert_array_equal(histogram.values, [-1.0, 1.0])
        np.testing.assert_allclose(histogram.weights, [0.5, 0.5])

    def test_binary_initial_distribution_is_exact_and_handles_zero_coupling(self):
        histogram = initial_binary_histogram(2.0, 0.2)
        np.testing.assert_array_equal(histogram.values, [-2.0, 2.0])
        np.testing.assert_allclose(histogram.weights, [0.2, 0.8])

        zero = initial_binary_histogram(0.0, 0.2)
        np.testing.assert_array_equal(zero.values, [0.0])
        np.testing.assert_allclose(zero.weights, [1.0])

    def test_signed_binning_keeps_signs_and_zero_and_sums_probabilities(self):
        values = np.array([-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0])
        weights = np.arange(1.0, 10.0)
        histogram = WeightedHistogram(values, weights)
        binned = bin_signed_histogram(histogram, max_bins=5)

        self.assertLessEqual(binned.size, 5)
        self.assertTrue(np.any(binned.values < 0.0))
        self.assertTrue(np.any(binned.values == 0.0))
        self.assertTrue(np.any(binned.values > 0.0))
        self.assertAlmostEqual(float(np.sum(binned.weights)), 1.0)
        self.assertAlmostEqual(
            float(np.sum(binned.weights[binned.values == 0.0])),
            float(np.sum(histogram.weights[histogram.values == 0.0])),
        )

    def test_negligible_tails_are_aggregated_separately_by_sign(self):
        histogram = WeightedHistogram(
            [-100.0, -1.0, 1.0, 100.0],
            [0.002, 0.998, 0.998, 0.002],
        )
        binned = bin_signed_histogram(
            histogram, max_bins=4, tail_probability=0.01
        )

        self.assertEqual(binned.size, 4)
        self.assertAlmostEqual(
            float(np.sum(binned.weights[binned.values == -100.0])),
            float(np.sum(histogram.weights[histogram.values == -100.0])),
        )
        self.assertAlmostEqual(
            float(np.sum(binned.weights[binned.values == 100.0])),
            float(np.sum(histogram.weights[histogram.values == 100.0])),
        )
        self.assertTrue(np.all(binned.values[binned.values < 0.0] < 0.0))
        self.assertTrue(np.all(binned.values[binned.values > 0.0] > 0.0))

    def test_exact_convolution_preserves_product_probabilities(self):
        first = WeightedHistogram([1.0, 2.0], [0.25, 0.75])
        second = WeightedHistogram([-1.0, 3.0], [0.4, 0.6])
        result = histogram_convolution(
            first, second, bond_move, max_histograms=4
        )
        np.testing.assert_array_equal(result.values, [0.0, 1.0, 4.0, 5.0])
        np.testing.assert_allclose(result.weights, [0.1, 0.3, 0.15, 0.45])

    def test_capped_convolution_bins_inputs_and_respects_output_cap(self):
        values = np.concatenate(
            (np.linspace(-5.0, -1.0, 20), np.linspace(1.0, 5.0, 20))
        )
        weights = np.full(values.size, 1.0 / values.size)
        histogram = WeightedHistogram(values, weights)
        result = histogram_convolution(
            histogram, histogram, bond_move, max_histograms=64
        )

        self.assertLessEqual(result.size, 64)
        self.assertAlmostEqual(float(np.sum(result.weights)), 1.0)

    def test_both_rg_topologies_accept_weighted_histograms(self):
        pxy = initial_binary_histogram(0.35, 0.2)
        pz = initial_binary_histogram(0.7, 0.1)
        next_xy = pxy_histogram_transform(pxy, pz, max_histograms=64)
        next_z = pz_histogram_transform(pxy, pz, max_histograms=64)

        for result in (next_xy, next_z):
            self.assertLessEqual(result.size, 64)
            self.assertAlmostEqual(float(np.sum(result.weights)), 1.0)

    def test_weighted_histogram_topologies_agree_at_isotropy(self):
        distribution = initial_binary_histogram(0.7, 0.2)
        next_xy = pxy_histogram_transform(
            distribution, distribution, max_histograms=4096
        )
        next_z = pz_histogram_transform(
            distribution, distribution, max_histograms=4096
        )
        np.testing.assert_array_equal(next_xy.values, next_z.values)
        np.testing.assert_array_equal(next_xy.weights, next_z.weights)

    def test_isotropic_pxy_step_matches_parent_hybrid_lattice_sequence(self):
        distribution = initial_binary_histogram(0.55, 0.247)
        cap = 4096
        p1 = histogram_convolution(
            distribution, distribution, bond_move, max_histograms=cap
        )
        p2 = histogram_convolution(p1, p1, decimate, max_histograms=cap)
        p3 = histogram_convolution(p2, p1, decimate, max_histograms=cap)
        p4 = histogram_convolution(p3, p3, bond_move, max_histograms=cap)
        p5 = histogram_convolution(p4, p4, bond_move, max_histograms=cap)
        p6 = histogram_convolution(
            distribution, distribution, decimate, max_histograms=cap
        )
        p7 = histogram_convolution(
            p6, distribution, decimate, max_histograms=cap
        )
        parent_result = histogram_convolution(
            p7, p5, bond_move, max_histograms=cap
        )
        target_result = pxy_histogram_transform(
            distribution, distribution, max_histograms=cap
        )

        np.testing.assert_array_equal(target_result.values, parent_result.values)
        np.testing.assert_array_equal(target_result.weights, parent_result.weights)

    def test_sink_classifier_uses_histogram_probability_weights(self):
        large = WeightedHistogram([1e5, -1e5], [0.5, 0.5])
        positive = WeightedHistogram([1e5], [1.0])
        self.assertEqual(
            flow_to_sink(positive, positive, max_steps=0)[0],
            "ferromagnetic",
        )
        self.assertEqual(
            flow_to_sink(large, large, max_steps=0)[0],
            "spin_glass",
        )


if __name__ == "__main__":
    unittest.main()

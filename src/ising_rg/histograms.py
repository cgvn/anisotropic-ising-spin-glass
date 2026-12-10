"""Weighted signed-histogram RG with deterministic pre-convolution binning."""

from dataclasses import dataclass
from math import isqrt
from typing import Callable

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .transforms import (
    MAX_HISTOGRAMS,
    _pxy_topology,
    _pz_topology,
    bond_move,
    decimate,
)


@dataclass(frozen=True)
class WeightedHistogram:
    """Discrete interaction distribution represented by values and weights."""

    values: NDArray[np.float64]
    weights: NDArray[np.float64]

    def __post_init__(self):
        values = np.asarray(self.values, dtype=np.float64).ravel()
        weights = np.asarray(self.weights, dtype=np.float64).ravel()
        if values.size == 0 or values.size != weights.size:
            raise ValueError("values and weights must have the same nonzero size")
        if not np.all(np.isfinite(values)):
            raise ValueError("histogram values must be finite")
        if not np.all(np.isfinite(weights)) or np.any(weights < 0.0):
            raise ValueError("histogram weights must be finite and nonnegative")
        positive_weight = weights > 0.0
        values = values[positive_weight]
        weights = weights[positive_weight]
        if weights.size == 0:
            raise ValueError("histogram weights must have positive total mass")

        unique_values, inverse = np.unique(values, return_inverse=True)
        unique_weights = np.bincount(
            inverse, weights=weights, minlength=unique_values.size
        )
        total_weight = float(np.sum(unique_weights))
        if not np.isfinite(total_weight) or total_weight <= 0.0:
            raise ValueError("histogram weights must have finite positive mass")
        normalized_weights = unique_weights / total_weight
        unique_values.setflags(write=False)
        normalized_weights.setflags(write=False)
        object.__setattr__(self, "values", unique_values)
        object.__setattr__(self, "weights", normalized_weights)

    @property
    def size(self):
        return int(self.values.size)


def initial_binary_histogram(coupling, negative_bond_probability):
    """Create the exact weighted two-delta initial distribution."""
    if not np.isfinite(coupling):
        raise ValueError("coupling must be finite")
    if not 0.0 <= negative_bond_probability <= 1.0:
        raise ValueError("negative_bond_probability must be in [0, 1]")
    return WeightedHistogram(
        values=np.array([coupling, -coupling], dtype=np.float64),
        weights=np.array(
            [1.0 - negative_bond_probability, negative_bond_probability],
            dtype=np.float64,
        ),
    )


def _bin_group(values, weights, bin_count):
    if values.size <= bin_count or values.min() == values.max():
        return values, weights
    edges = np.linspace(float(values.min()), float(values.max()), bin_count + 1)
    indices = np.searchsorted(edges[1:-1], values, side="right")
    bin_weights = np.bincount(indices, weights=weights, minlength=bin_count)
    populated = bin_weights > 0.0
    weighted_values = np.bincount(
        indices, weights=weights * values, minlength=bin_count
    )
    representatives = weighted_values[populated] / bin_weights[populated]
    return representatives, bin_weights[populated]


def _separate_negligible_tail(values, weights, tail_probability, sign):
    if tail_probability == 0.0:
        return values, weights, None
    order = np.argsort(values)
    if sign == "positive":
        order = order[::-1]
    cumulative = 0.0
    tail_indices = []
    for index in order:
        weight = float(weights[index])
        if cumulative + weight > tail_probability:
            break
        cumulative += weight
        tail_indices.append(index)
    if not tail_indices:
        return values, weights, None

    tail_mask = np.zeros(values.size, dtype=bool)
    tail_mask[tail_indices] = True
    tail_values = values[tail_mask]
    tail_weights = weights[tail_mask]
    tail_mass = float(np.sum(tail_weights))
    tail_mean = float(np.sum(tail_values * tail_weights) / tail_mass)
    return (
        values[~tail_mask],
        weights[~tail_mask],
        (tail_mean, tail_mass),
    )


def bin_signed_histogram(histogram, max_bins, *, tail_probability=1e-12):
    """Compress values into equal-width positive/negative bins independently.

    Bin representatives are probability-weighted means and bin probabilities
    are summed. Exact zero interactions are kept in their own bin. When both
    signs are present, the available bins are split as evenly as possible
    between them. The extreme interactions whose cumulative probability for
    either sign does not exceed ``tail_probability`` are collected into one
    weighted-mean tail bin for that sign. The paper does not specify the
    numerical tail threshold or sign-bin allocation.
    """
    if not isinstance(histogram, WeightedHistogram):
        raise TypeError("histogram must be a WeightedHistogram")
    if not isinstance(max_bins, (int, np.integer)) or max_bins < 1:
        raise ValueError("max_bins must be a positive integer")
    if not np.isfinite(tail_probability) or not 0.0 <= tail_probability < 1.0:
        raise ValueError("tail_probability must be finite and in [0, 1)")
    if histogram.size <= max_bins:
        return histogram

    positive = histogram.values > 0.0
    negative = histogram.values < 0.0
    zero = histogram.values == 0.0
    sign_groups = []
    for sign, mask in (("positive", positive), ("negative", negative)):
        if np.any(mask):
            core_values, core_weights, tail = _separate_negligible_tail(
                histogram.values[mask],
                histogram.weights[mask],
                tail_probability,
                sign,
            )
            sign_groups.append((core_values, core_weights, tail))

    zero_bins = 1 if np.any(zero) else 0
    required_bins = zero_bins + sum(
        int(core_values.size > 0) + int(tail is not None)
        for core_values, _, tail in sign_groups
    )
    if max_bins < required_bins:
        raise ValueError("max_bins cannot preserve all present interaction signs")

    sign_budget = max_bins - zero_bins
    base, extra = divmod(sign_budget, len(sign_groups)) if sign_groups else (0, 0)
    pieces = []
    if zero_bins:
        pieces.append((histogram.values[zero], histogram.weights[zero]))
    for sign_index, (core_values, core_weights, tail) in enumerate(sign_groups):
        allocation = base + (1 if sign_index < extra else 0)
        if tail is not None:
            allocation -= 1
            pieces.append(
                (
                    np.array([tail[0]], dtype=np.float64),
                    np.array([tail[1]], dtype=np.float64),
                )
            )
        if core_values.size:
            values, weights = _bin_group(core_values, core_weights, allocation)
            pieces.append((values, weights))

    values = np.concatenate([piece[0] for piece in pieces])
    weights = np.concatenate([piece[1] for piece in pieces])
    return WeightedHistogram(values, weights)


def _input_bin_budgets(first_size, second_size, max_histograms):
    if first_size * second_size <= max_histograms:
        return first_size, second_size

    root = isqrt(max_histograms)
    if first_size <= root:
        return first_size, max(1, max_histograms // first_size)
    if second_size <= root:
        return max(1, max_histograms // second_size), second_size
    first_budget = root
    second_budget = max(1, max_histograms // first_budget)
    return first_budget, second_budget


def histogram_convolution(
    first,
    second,
    operation: Callable[[ArrayLike, ArrayLike], ArrayLike],
    *,
    max_histograms=MAX_HISTOGRAMS,
    tail_probability=1e-12,
):
    """Convolve two weighted histograms, binning inputs before exceeding cap."""
    if not isinstance(first, WeightedHistogram) or not isinstance(
        second, WeightedHistogram
    ):
        raise TypeError("inputs must be WeightedHistogram instances")
    if not isinstance(max_histograms, (int, np.integer)) or max_histograms < 1:
        raise ValueError("max_histograms must be a positive integer")
    if not np.isfinite(tail_probability) or not 0.0 <= tail_probability < 1.0:
        raise ValueError("tail_probability must be finite and in [0, 1)")

    first_budget, second_budget = _input_bin_budgets(
        first.size, second.size, max_histograms
    )
    if first.size > first_budget:
        first = bin_signed_histogram(
            first, first_budget, tail_probability=tail_probability
        )
    if second.size > second_budget:
        second = bin_signed_histogram(
            second, second_budget, tail_probability=tail_probability
        )

    values = np.asarray(
        operation(first.values[:, np.newaxis], second.values[np.newaxis, :]),
        dtype=np.float64,
    ).ravel()
    weights = np.multiply.outer(first.weights, second.weights).ravel()
    return WeightedHistogram(values, weights)


def _histogram_transform(
    operation, first, second, max_histograms, tail_probability
):
    def move(left, right):
        return histogram_convolution(
            left,
            right,
            bond_move,
            max_histograms=max_histograms,
            tail_probability=tail_probability,
        )

    def series(left, right):
        return histogram_convolution(
            left,
            right,
            decimate,
            max_histograms=max_histograms,
            tail_probability=tail_probability,
        )

    return operation(first, second, move=move, series=series)


def pxy_histogram_transform(
    pxy,
    pz,
    *,
    max_histograms=MAX_HISTOGRAMS,
    tail_probability=1e-12,
):
    """Apply the documented Pxy topology to weighted signed histograms."""
    if not isinstance(pxy, WeightedHistogram) or not isinstance(
        pz, WeightedHistogram
    ):
        raise TypeError("Pxy and Pz must be WeightedHistogram instances")
    return _histogram_transform(
        _pxy_topology,
        pxy,
        pz,
        max_histograms=max_histograms,
        tail_probability=tail_probability,
    )


def pz_histogram_transform(
    pxy,
    pz,
    *,
    max_histograms=MAX_HISTOGRAMS,
    tail_probability=1e-12,
):
    """Apply the current Pz topology interpretation to weighted histograms."""
    if not isinstance(pxy, WeightedHistogram) or not isinstance(
        pz, WeightedHistogram
    ):
        raise TypeError("Pxy and Pz must be WeightedHistogram instances")
    return _histogram_transform(
        _pz_topology,
        pxy,
        pz,
        max_histograms=max_histograms,
        tail_probability=tail_probability,
    )

"""Bond transformations and the recoverable part of the hierarchical RG.

Distributions are represented by equal-weight empirical samples. Each binary
convolution pairs independently permuted full input samples when their size
matches ``sample_size``; otherwise it samples with replacement. A
caller-supplied NumPy generator makes this approximation reproducible.
"""

from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

MAX_HISTOGRAMS = 90_000
MAX_SAMPLES = 1_000_000
FloatArray = NDArray[np.float64]
NishimoriBranch = Literal["plus", "minus"]


def _as_finite_array(values: ArrayLike, name: str) -> FloatArray:
    result = np.asarray(values, dtype=np.float64)
    if result.size == 0:
        raise ValueError("{} must not be empty".format(name))
    if not np.all(np.isfinite(result)):
        raise ValueError("{} must contain only finite interactions".format(name))
    return result


def bond_move(k1: ArrayLike, k2: ArrayLike) -> FloatArray:
    """Combine two parallel bonds according to ``K_eff = K1 + K2``."""
    first = _as_finite_array(k1, "k1")
    second = _as_finite_array(k2, "k2")
    return first + second


def _log_cosh(value: FloatArray) -> FloatArray:
    absolute = np.abs(value)
    return absolute + np.log1p(np.exp(-2.0 * absolute)) - np.log(2.0)


def _log_sinh_absolute(value: FloatArray) -> FloatArray:
    absolute = np.abs(value)
    result = np.empty_like(absolute)
    small_nonzero = (absolute < 20.0) & (absolute > 0.0)
    result[small_nonzero] = np.log(absolute[small_nonzero]) + np.log(
        np.sinh(absolute[small_nonzero]) / absolute[small_nonzero]
    )
    large = absolute >= 20.0
    result[large] = (
        absolute[large]
        - np.log(2.0)
        + np.log1p(-np.exp(-2.0 * absolute[large]))
    )
    result[absolute == 0.0] = -np.inf
    return result


def decimate(k1: ArrayLike, k2: ArrayLike) -> FloatArray:
    """Combine two series bonds by tracing out their shared spin.

    Evaluates ``0.5 * log(cosh(K1 + K2) / cosh(K1 - K2))`` using a stable
    log-cosh expression.
    """
    first = _as_finite_array(k1, "k1")
    second = _as_finite_array(k2, "k2")
    first, second = np.broadcast_arrays(first, second)
    result = 0.5 * (_log_cosh(first + second) - _log_cosh(first - second))

    # The log-cosh difference loses relative precision when the exact result
    # is tiny. Use cosh(a+b)/cosh(a-b) = 1 + 2*sinh(a)*sinh(b)/cosh(a-b)
    # in that regime; log magnitudes avoid overflow for the larger operand.
    small_operand = np.minimum(np.abs(first), np.abs(second)) < 1e-4
    if np.any(small_operand):
        mask = np.asarray(small_operand).reshape(-1)
        a = first.reshape(-1)[mask]
        b = second.reshape(-1)[mask]
        log_ratio_magnitude = (
            np.log(2.0)
            + _log_sinh_absolute(a)
            + _log_sinh_absolute(b)
            - _log_cosh(a - b)
        )
        ratio_magnitude = np.exp(log_ratio_magnitude)
        signed_ratio = np.sign(a) * np.sign(b) * ratio_magnitude
        result_values = result.reshape(-1).copy()
        result_values[mask] = 0.5 * np.log1p(signed_ratio)
        result = result_values.reshape(result.shape)
    return result


def _sampled_convolution(transform, first, second, sample_size, rng):
    first_values = _as_finite_array(first, "first distribution").ravel()
    second_values = _as_finite_array(second, "second distribution").ravel()

    def indices(size):
        if size == sample_size:
            return rng.permutation(size)
        return rng.integers(size, size=sample_size)

    first_indices = indices(first_values.size)
    second_indices = indices(second_values.size)
    return np.asarray(
        transform(first_values[first_indices], second_values[second_indices]),
        dtype=np.float64,
    )


def _validate_sample_size(sample_size):
    if not isinstance(sample_size, (int, np.integer)):
        raise ValueError("sample_size must be an integer")
    if not 1 <= sample_size <= MAX_SAMPLES:
        raise ValueError(
            "sample_size must be between 1 and {}".format(MAX_SAMPLES)
        )


def initial_binary_distribution(
    coupling,
    negative_bond_probability,
    *,
    sample_size=MAX_HISTOGRAMS,
    rng,
):
    """Sample ``(1-p) delta(K-coupling) + p delta(K+coupling)``.

    For positive ``coupling``, ``p`` is the fraction of antiferromagnetic
    (negative) bonds. The random generator is required; no seed is implicit.
    """
    if not np.isfinite(coupling):
        raise ValueError("coupling must be finite")
    if not 0.0 <= negative_bond_probability <= 1.0:
        raise ValueError("negative_bond_probability must be in [0, 1]")
    _validate_sample_size(sample_size)
    if not isinstance(rng, np.random.Generator):
        raise TypeError("rng must be a numpy.random.Generator")
    negative_count = int(np.floor(negative_bond_probability * sample_size + 0.5))
    samples = np.full(sample_size, coupling, dtype=np.float64)
    samples[:negative_count] = -coupling
    rng.shuffle(samples)
    return samples


def _probability_from_log_odds(log_odds):
    """Compute 1 / (1 + exp(log_odds)) without overflow."""
    if log_odds >= 0.0:
        exp_negative = np.exp(-log_odds)
        return float(exp_negative / (1.0 + exp_negative))
    exp_positive = np.exp(log_odds)
    return float(1.0 / (1.0 + exp_positive))


def nishimori_probability(coupling, *, branch="plus"):
    """Return ``p`` from ``(1-p)/p = exp(±2K)``.

    ``branch="plus"`` selects the plus sign in the exponent, and ``"minus"``
    selects the minus sign.
    """
    if not np.isfinite(coupling):
        raise ValueError("coupling must be finite")
    if branch not in ("plus", "minus"):
        raise ValueError("branch must be 'plus' or 'minus'")
    sign = 1.0 if branch == "plus" else -1.0
    return _probability_from_log_odds(sign * 2.0 * coupling)


def nishimori_coupling(negative_bond_probability, *, branch="plus"):
    """Invert :func:`nishimori_probability` for ``0 < p < 1``."""
    if not 0.0 < negative_bond_probability < 1.0:
        raise ValueError("negative_bond_probability must be strictly between 0 and 1")
    if branch not in ("plus", "minus"):
        raise ValueError("branch must be 'plus' or 'minus'")
    sign = 1.0 if branch == "plus" else -1.0
    log_odds = np.log1p(-negative_bond_probability) - np.log(
        negative_bond_probability
    )
    return float(sign * 0.5 * log_odds)


def pxy_transform(
    pxy,
    pz,
    *,
    sample_size=MAX_HISTOGRAMS,
    rng,
):
    """Apply the paper's stated 12-operation, 27-input Pxy transformation.

    Each move/decimation operation is an independent sampled convolution,
    including repeated uses of the same intermediate distribution.
    """
    _validate_sample_size(sample_size)
    if not isinstance(rng, np.random.Generator):
        raise TypeError("rng must be a numpy.random.Generator")
    pxy = _as_finite_array(pxy, "Pxy").ravel()
    pz = _as_finite_array(pz, "Pz").ravel()

    def move(first, second):
        return _sampled_convolution(
            bond_move, first, second, sample_size, rng
        )

    def series(first, second):
        return _sampled_convolution(decimate, first, second, sample_size, rng)

    return _pxy_topology(pxy, pz, move=move, series=series)


def _pxy_topology(pxy, pz, *, move, series):
    p1 = move(pxy, pxy)
    p2 = move(pz, pz)
    p3 = series(p1, p1)
    p4 = series(p2, p1)
    p5 = series(pxy, pxy)
    p6 = series(p3, p1)
    p7 = series(p4, p2)
    p8 = series(p5, pxy)
    p9 = move(p6, p7)
    p10 = move(p7, p7)
    p11 = move(p9, p10)
    return move(p11, p8)


def pz_transform(pxy, pz, *, sample_size=MAX_HISTOGRAMS, rng):
    """Apply the current interpretation of the 27-input ``Pz'`` graph.

    Section III specifies 27 inputs and refers to the lower Figure 2 graph,
    but does not enumerate its operations. This implementation interprets
    that graph as four parallel branches, each formed from parallel ``Pxy``
    pairs in series with a parallel ``Pz`` pair and another ``Pxy`` pair,
    plus a three-``Pz`` series branch. Treat this topology as unverified.
    """
    _validate_sample_size(sample_size)
    if not isinstance(rng, np.random.Generator):
        raise TypeError("rng must be a numpy.random.Generator")
    pxy = _as_finite_array(pxy, "Pxy").ravel()
    pz = _as_finite_array(pz, "Pz").ravel()

    def move(first, second):
        return _sampled_convolution(
            bond_move, first, second, sample_size, rng
        )

    def series(first, second):
        return _sampled_convolution(decimate, first, second, sample_size, rng)

    return _pz_topology(pxy, pz, move=move, series=series)


def _pz_topology(pxy, pz, *, move, series):
    xy_pair = move(pxy, pxy)
    z_pair = move(pz, pz)
    side_branch = series(series(xy_pair, z_pair), xy_pair)
    central_branch = series(series(pz, pz), pz)
    two_side_branches = move(side_branch, side_branch)
    four_side_branches = move(two_side_branches, two_side_branches)
    return move(four_side_branches, central_branch)

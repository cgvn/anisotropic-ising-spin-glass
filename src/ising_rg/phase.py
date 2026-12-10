"""Finite-distribution classification against the phase sinks in the paper."""

import numpy as np

from .histograms import (
    WeightedHistogram,
    pxy_histogram_transform,
    pz_histogram_transform,
)


_SINKS = {
    ("positive", "zero", "positive", "zero"): "ferromagnetic",
    ("zero", "negative", "zero", "negative"): "antiferromagnetic",
    ("zero", "negative", "positive", "zero"): "columnar",
    ("positive", "zero", "zero", "negative"): "layered",
    ("positive", "negative", "positive", "negative"): "spin_glass",
    ("zero", "zero", "zero", "zero"): "paramagnetic",
}


def _sign_activity(distribution, *, growth_threshold, zero_threshold, min_fraction):
    if isinstance(distribution, WeightedHistogram):
        values = distribution.values
        weights = distribution.weights
    else:
        values = np.asarray(distribution, dtype=np.float64).ravel()
        if values.size == 0 or not np.all(np.isfinite(values)):
            raise ValueError("each distribution must contain finite samples")
        weights = np.full(values.size, 1.0 / values.size, dtype=np.float64)

    positive = values > 0.0
    negative = values < 0.0

    def activity(mask, sign):
        fraction = float(np.sum(weights[mask]))
        mean = (
            float(np.sum(np.abs(values[mask]) * weights[mask]) / fraction)
            if fraction > 0.0
            else 0.0
        )
        if mean <= zero_threshold:
            return "zero"
        if mean >= growth_threshold and fraction >= min_fraction:
            return sign
        return "undetermined"

    return (
        activity(positive, "positive"),
        activity(negative, "negative"),
    )


def classify_phase_sink(
    pxy,
    pz,
    *,
    growth_threshold=1e3,
    zero_threshold=1e-8,
    min_fraction=1e-3,
):
    """Classify a finite RG iterate using the signed-mean sink table.

    Returns the phase name or ``None`` while a flow is transient/ambiguous.
    Accepts either equal-weight samples or a weighted histogram. The
    thresholds and minimum retained sign weight are numerical controls, not
    parameters reported by the paper.
    """
    if not 0.0 <= min_fraction <= 1.0:
        raise ValueError("min_fraction must be in [0, 1]")
    if not np.isfinite(growth_threshold) or growth_threshold <= zero_threshold:
        raise ValueError("growth_threshold must be finite and exceed zero_threshold")
    if not np.isfinite(zero_threshold) or zero_threshold < 0.0:
        raise ValueError("zero_threshold must be finite and nonnegative")

    xy_activity = _sign_activity(
        pxy,
        growth_threshold=growth_threshold,
        zero_threshold=zero_threshold,
        min_fraction=min_fraction,
    )
    z_activity = _sign_activity(
        pz,
        growth_threshold=growth_threshold,
        zero_threshold=zero_threshold,
        min_fraction=min_fraction,
    )
    signature = xy_activity + z_activity
    return _SINKS.get(signature)


def rg_step(
    pxy,
    pz,
    *,
    sample_size=None,
    rng=None,
    max_histograms=None,
    tail_probability=1e-12,
):
    """Run one coupled two-distribution RG step."""
    if isinstance(pxy, WeightedHistogram) and isinstance(pz, WeightedHistogram):
        kwargs = {}
        if max_histograms is not None:
            kwargs["max_histograms"] = max_histograms
        kwargs["tail_probability"] = tail_probability
        return (
            pxy_histogram_transform(pxy, pz, **kwargs),
            pz_histogram_transform(pxy, pz, **kwargs),
        )
    if isinstance(pxy, WeightedHistogram) or isinstance(pz, WeightedHistogram):
        raise TypeError("Pxy and Pz must use the same distribution representation")

    from .transforms import pxy_transform, pz_transform

    if sample_size is None or rng is None:
        raise ValueError("sample_size and rng are required for empirical samples")

    next_pxy = pxy_transform(pxy, pz, sample_size=sample_size, rng=rng)
    next_pz = pz_transform(pxy, pz, sample_size=sample_size, rng=rng)
    return next_pxy, next_pz


def flow_to_sink(
    pxy,
    pz,
    *,
    rng=None,
    sample_size=None,
    max_steps=80,
    growth_threshold=1e3,
    zero_threshold=1e-8,
    min_fraction=1e-3,
    max_histograms=None,
    tail_probability=1e-12,
):
    """Iterate until a tabulated sink is reached or ``max_steps`` is exhausted.

    Returns ``(phase_or_none, completed_steps, final_pxy, final_pz)``.
    """
    if not isinstance(max_steps, int) or max_steps < 0:
        raise ValueError("max_steps must be a nonnegative integer")
    if isinstance(pxy, WeightedHistogram) != isinstance(pz, WeightedHistogram):
        raise TypeError("Pxy and Pz must use the same distribution representation")
    if isinstance(pxy, WeightedHistogram):
        current_xy, current_z = pxy, pz
    else:
        current_xy = np.asarray(pxy, dtype=np.float64).ravel()
        current_z = np.asarray(pz, dtype=np.float64).ravel()
    for completed in range(max_steps + 1):
        phase = classify_phase_sink(
            current_xy,
            current_z,
            growth_threshold=growth_threshold,
            zero_threshold=zero_threshold,
            min_fraction=min_fraction,
        )
        if phase is not None or completed == max_steps:
            return phase, completed, current_xy, current_z
        current_xy, current_z = rg_step(
            current_xy,
            current_z,
            sample_size=sample_size,
            rng=rng,
            max_histograms=max_histograms,
            tail_probability=tail_probability,
        )
    raise RuntimeError("unreachable RG flow state")

"""Reproducible information-loss and inverse-RG experiment.

Run from the repository root with:
    python experiments/inverse_rg/experiment.py --output experiments/inverse_rg/output

This operates on labeled one-step 27-bond blocks and on the repository's
finite-sample marginal-distribution RG. It does not construct a spatial
microscopic lattice configuration.
"""

import argparse
import copy
import csv
import json
import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from ising_rg.histograms import WeightedHistogram, bin_signed_histogram
from ising_rg.transforms import (
    _pxy_topology,
    _pz_topology,
    bond_move,
    decimate,
    initial_binary_distribution,
)


DEFAULT_CASES = (
    {
        "name": "mixed_r5_sg",
        "Kxy": 20.0 / 7.0,
        "Kz": 10.0 / 7.0,
        "pxy": 0.2362109375,
        "pz": 0.2362109375,
        "role": "previously analyzed mixed R5 SG-side point",
    },
    {
        "name": "transverse_r5_sg",
        "Kxy": 4.0,
        "Kz": 2.0,
        "pxy": 0.35846875,
        "pz": 0.0,
        "role": "previously analyzed transverse R5 SG-side point",
    },
    {
        "name": "ferromagnetic_control",
        "Kxy": 1.2,
        "Kz": 0.6,
        "pxy": 0.05,
        "pz": 0.05,
        "role": "low-disorder control; phase is not inferred here",
    },
    {
        "name": "paramagnetic_control",
        "Kxy": 0.1,
        "Kz": 0.05,
        "pxy": 0.5,
        "pz": 0.5,
        "role": "weak-coupling high-disorder control",
    },
    {
        "name": "nonfrustrated_control",
        "Kxy": 0.8,
        "Kz": 0.4,
        "pxy": 0.0,
        "pz": 0.0,
        "role": "all-positive-bond control",
    },
)

TOPOLOGIES = {"Pxy": _pxy_topology, "Pz": _pz_topology}
EXPECTED_OPERATION_COUNTS = {"Pxy": 12, "Pz": 9}


def _combine(operation, left, right):
    return (operation, copy.deepcopy(left), copy.deepcopy(right))


def _build_expression(topology):
    """Expand a distribution topology into distinct labeled bond leaves."""
    return topology(
        "xy",
        "z",
        move=lambda left, right: _combine("move", left, right),
        series=lambda left, right: _combine("series", left, right),
    )


def _leaf_kinds(expression):
    if expression in ("xy", "z"):
        return [expression]
    return _leaf_kinds(expression[1]) + _leaf_kinds(expression[2])


def block_input_layout(topology_name):
    if topology_name not in TOPOLOGIES:
        raise ValueError("topology_name must be 'Pxy' or 'Pz'")
    kinds = _leaf_kinds(_build_expression(TOPOLOGIES[topology_name]))
    if len(kinds) != 27:
        raise RuntimeError(
            "{} expression has {} leaves, expected 27".format(
                topology_name, len(kinds)
            )
        )
    return tuple("{}_{:02d}".format(kind, index + 1) for index, kind in enumerate(kinds))


def evaluate_block(topology_name, couplings):
    """Evaluate a block and retain each intermediate effective coupling."""
    expression = _build_expression(TOPOLOGIES[topology_name])
    values = np.asarray(couplings, dtype=np.float64).ravel()
    if values.size != 27:
        raise ValueError("a hierarchical block requires exactly 27 couplings")
    if not np.all(np.isfinite(values)):
        raise ValueError("couplings must be finite")
    cursor = [0]
    intermediates = []

    def evaluate(node):
        if node == "xy" or node == "z":
            result = float(values[cursor[0]])
            cursor[0] += 1
            return result
        left = evaluate(node[1])
        right = evaluate(node[2])
        operation = bond_move if node[0] == "move" else decimate
        effective = float(operation([left], [right])[0])
        intermediates.append(
            {
                "operation_index": len(intermediates) + 1,
                "operation": node[0],
                "left_input": left,
                "right_input": right,
                "effective_coupling": effective,
            }
        )
        return effective

    result = evaluate(expression)
    if cursor[0] != values.size:
        raise RuntimeError("block expression did not consume all inputs")
    return result, intermediates


def block_output(topology_name, couplings):
    """Evaluate one deterministic scalar output from 27 labeled input bonds."""
    return evaluate_block(topology_name, couplings)[0]


def block_jacobian(topology_name, couplings, relative_step=1e-6):
    """Central finite-difference Jacobian, shape (1, 27)."""
    values = np.asarray(couplings, dtype=np.float64).ravel()
    if values.size != 27:
        raise ValueError("a hierarchical block requires exactly 27 couplings")
    if not np.isfinite(relative_step) or relative_step <= 0.0:
        raise ValueError("relative_step must be finite and positive")
    result = np.empty((1, values.size), dtype=np.float64)
    for index, value in enumerate(values):
        step = relative_step * max(1.0, abs(float(value)))
        upper = values.copy()
        lower = values.copy()
        upper[index] += step
        lower[index] -= step
        result[0, index] = (
            block_output(topology_name, upper)
            - block_output(topology_name, lower)
        ) / (2.0 * step)
    return result


def _fit_output(topology_name, target, start, bound, tolerance, max_iterations=80):
    """Damped Gauss-Newton fit of one scalar block output."""
    current = np.clip(np.asarray(start, dtype=np.float64).copy(), -bound, bound)
    for iteration in range(max_iterations):
        residual = float(target - block_output(topology_name, current))
        if abs(residual) <= tolerance:
            break
        gradient = block_jacobian(topology_name, current)[0]
        norm_squared = float(np.dot(gradient, gradient))
        if not np.isfinite(norm_squared) or norm_squared <= 1e-24:
            break
        direction = residual * gradient / norm_squared
        old_error = abs(residual)
        accepted = False
        factor = 1.0
        for _ in range(16):
            candidate = np.clip(current + factor * direction, -bound, bound)
            if abs(target - block_output(topology_name, candidate)) < old_error:
                current = candidate
                accepted = True
                break
            factor *= 0.5
        if not accepted:
            break
    final_residual = abs(target - block_output(topology_name, current))
    return {
        "solution": current,
        "iterations": iteration + 1,
        "absolute_output_residual": float(final_residual),
        "converged": bool(final_residual <= tolerance),
    }


def analyze_block(topology_name, couplings, rng, inverse_starts=4):
    values = np.asarray(couplings, dtype=np.float64).ravel()
    output, intermediates = evaluate_block(topology_name, values)
    jacobian = block_jacobian(topology_name, values)
    _, singular_values, right_vectors = np.linalg.svd(
        jacobian, full_matrices=True
    )
    rank_tolerance = (
        singular_values[0] * max(jacobian.shape) * np.finfo(float).eps * 100.0
        if singular_values.size and singular_values[0] > 0.0
        else 0.0
    )
    rank = int(np.count_nonzero(singular_values > rank_tolerance))
    null_direction = right_vectors[rank]
    perturbation_size = 1e-3 * max(1.0, float(np.linalg.norm(values)) / math.sqrt(27))
    perturbed = values + perturbation_size * null_direction
    null_output_change = abs(block_output(topology_name, perturbed) - output)

    collision_input = values.copy()
    collision_delta = 1e-3 * max(1.0, float(np.max(np.abs(values))))
    collision_input[0] += collision_delta
    collision_input[1] -= collision_delta
    exact_collision_error = abs(
        block_output(topology_name, collision_input) - output
    )

    bound = max(1.0, float(np.max(np.abs(values))) * 2.0)
    inversions = []
    for _ in range(inverse_starts):
        start = rng.uniform(-bound, bound, size=27)
        fit = _fit_output(
            topology_name,
            output,
            start,
            bound=bound,
            tolerance=1e-9 * max(1.0, abs(output)),
        )
        fit["distance_from_original_l2"] = float(
            np.linalg.norm(fit.pop("solution") - values)
        )
        inversions.append(fit)

    converged_inversions = [item for item in inversions if item["converged"]]
    return {
        "topology": topology_name,
        "input_count": int(values.size),
        "input_labels": list(block_input_layout(topology_name)),
        "input_kinds": [name.split("_")[0] for name in block_input_layout(topology_name)],
        "input_couplings": values.tolist(),
        "output": float(output),
        "intermediate_couplings": intermediates,
        "jacobian_shape": list(jacobian.shape),
        "jacobian_rank": rank,
        "jacobian_rank_tolerance": float(rank_tolerance),
        "singular_values": singular_values.tolist(),
        "nullity": int(values.size - rank),
        "null_direction_max_component": float(np.max(np.abs(null_direction))),
        "null_direction_perturbation_l2": float(perturbation_size),
        "null_direction_output_change": float(null_output_change),
        "move_pair_collision_input_l2": float(
            np.linalg.norm(collision_input - values)
        ),
        "move_pair_collision_output_error": float(exact_collision_error),
        "inverse_multistart": inversions,
        "inverse_best_output_residual": min(
            item["absolute_output_residual"] for item in inversions
        ),
        "inverse_best_converged_distance_from_original_l2": (
            min(item["distance_from_original_l2"] for item in converged_inversions)
            if converged_inversions
            else None
        ),
        "inverse_success_count": len(converged_inversions),
        "inverse_start_count": int(inverse_starts),
    }


def _apply_traced_transform(topology, first, second, rng=None, pairings=None):
    cursor = [0]
    recorded = []
    if (rng is None) == (pairings is None):
        raise ValueError("provide exactly one of rng or pairings")

    def convolve(operation, left, right):
        left = np.asarray(left, dtype=np.float64).ravel()
        right = np.asarray(right, dtype=np.float64).ravel()
        if left.size != right.size:
            raise ValueError("distribution sample sizes must match")
        if pairings is None:
            left_indices = rng.permutation(left.size).astype(np.int32)
            right_indices = rng.permutation(right.size).astype(np.int32)
        else:
            if cursor[0] >= len(pairings):
                raise ValueError("pairing plan has too few operations")
            left_indices, right_indices = pairings[cursor[0]]
            if left_indices.size != left.size or right_indices.size != right.size:
                raise ValueError("pairing plan sample size does not match")
        cursor[0] += 1
        recorded.append((left_indices, right_indices))
        return operation(left[left_indices], right[right_indices])

    output = topology(
        first,
        second,
        move=lambda left, right: convolve(bond_move, left, right),
        series=lambda left, right: convolve(decimate, left, right),
    )
    expected = EXPECTED_OPERATION_COUNTS[
        "Pxy" if topology is _pxy_topology else "Pz"
    ]
    if cursor[0] != expected:
        raise RuntimeError(
            "topology invoked {} operations; expected {}".format(cursor[0], expected)
        )
    return np.asarray(output, dtype=np.float64), recorded


def _run_flow(initial_xy, initial_z, steps, pairing_rng, pairing_plans=None):
    raw_xy = [np.asarray(initial_xy, dtype=np.float64).copy()]
    raw_z = [np.asarray(initial_z, dtype=np.float64).copy()]
    plans_xy = []
    plans_z = []
    for step in range(steps):
        replay_xy = None if pairing_plans is None else pairing_plans[0][step]
        replay_z = None if pairing_plans is None else pairing_plans[1][step]
        next_xy, plan_xy = _apply_traced_transform(
            _pxy_topology,
            raw_xy[-1],
            raw_z[-1],
            rng=pairing_rng if pairing_plans is None else None,
            pairings=replay_xy,
        )
        next_z, plan_z = _apply_traced_transform(
            _pz_topology,
            raw_xy[-1],
            raw_z[-1],
            rng=pairing_rng if pairing_plans is None else None,
            pairings=replay_z,
        )
        plans_xy.append(plan_xy)
        plans_z.append(plan_z)
        raw_xy.append(next_xy)
        raw_z.append(next_z)
    return (raw_xy, raw_z), (plans_xy, plans_z)


def _normalise_trajectory(raw):
    normalized = []
    scales = []
    for state in raw:
        scale = float(np.mean(np.abs(state)))
        scales.append(scale)
        normalized.append(state / scale if scale > 0.0 else state.copy())
    return normalized, np.asarray(scales, dtype=np.float64)


def _numeric_diagnostics(raw_xy, raw_z):
    records = []
    for direction, trajectory in (("Pxy", raw_xy), ("Pz", raw_z)):
        for step, state in enumerate(trajectory):
            absolute = np.abs(state)
            nonzero = absolute[absolute > 0.0]
            records.append(
                {
                    "step": int(step),
                    "direction": direction,
                    "mean_abs": float(np.mean(absolute)),
                    "zero_count": int(np.count_nonzero(absolute == 0.0)),
                    "subnormal_count": int(
                        np.count_nonzero(
                            (absolute > 0.0)
                            & (absolute < np.finfo(np.float64).tiny)
                        )
                    ),
                    "minimum_nonzero_abs": (
                        float(np.min(nonzero)) if nonzero.size else None
                    ),
                    "all_finite": bool(np.all(np.isfinite(state))),
                }
            )
    return records


def _histogram_summary(samples, bin_count):
    histogram = WeightedHistogram(
        samples, np.full(samples.size, 1.0 / samples.size, dtype=np.float64)
    )
    compressed = bin_signed_histogram(
        histogram, max_bins=bin_count, tail_probability=0.0
    )
    errors = []
    for value in samples:
        candidates = compressed.values[
            (compressed.values == 0.0)
            | (np.sign(compressed.values) == np.sign(value))
        ]
        if candidates.size == 0:
            candidates = compressed.values
        errors.append(float(np.min(np.abs(candidates - value))))
    rms_error = float(np.sqrt(np.mean(np.square(errors))))
    return compressed, rms_error


def _representation_collision_checks(initial_xy, initial_z, bin_count):
    checks = {}
    for direction, state in (("Pxy", initial_xy), ("Pz", initial_z)):
        state = np.asarray(state, dtype=np.float64)
        scale = float(np.mean(np.abs(state)))
        scaled = 2.0 * state
        scaled_normalized = (
            scaled / float(np.mean(np.abs(scaled)))
            if scale > 0.0
            else scaled.copy()
        )
        normalized = state / scale if scale > 0.0 else state.copy()
        permuted = np.roll(normalized, 1)
        first_histogram, _ = _histogram_summary(normalized, bin_count)
        second_histogram, _ = _histogram_summary(permuted, bin_count)
        checks[direction] = {
            "scale_collision": {
                "raw_input_l2_difference": float(np.linalg.norm(scaled - state)),
                "normalized_max_abs_difference": float(
                    np.max(np.abs(scaled_normalized - normalized))
                ),
                "scale_before": scale,
                "scale_after": float(np.mean(np.abs(scaled))),
            },
            "sample_order_collision": {
                "meaning": "sample indices/ancestry are changed by a permutation; the marginal distribution is unchanged",
                "raw_sample_array_l2_difference": float(
                    np.linalg.norm(permuted - normalized)
                ),
                "histogram_values_equal": bool(
                    np.array_equal(first_histogram.values, second_histogram.values)
                ),
                "histogram_weights_equal": bool(
                    np.array_equal(first_histogram.weights, second_histogram.weights)
                ),
                "histogram_bin_count": int(first_histogram.size),
            },
        }
    return checks


def _serialize_pairings(plans, operation_count, steps, sample_size):
    result = np.empty(
        (steps, operation_count, 2, sample_size), dtype=np.int32
    )
    for step, plan in enumerate(plans):
        if len(plan) != operation_count:
            raise RuntimeError("unexpected operation count in pairing plan")
        for operation, (left, right) in enumerate(plan):
            result[step, operation, 0] = left
            result[step, operation, 1] = right
    return result


def replay_saved_trajectory(path):
    """Recreate a saved finite-sample RG trajectory from its stored pairings."""
    with np.load(path) as data:
        initial_xy = data["initial_xy"].copy()
        initial_z = data["initial_z"].copy()
        pairings_xy = data["pairings_xy"].copy()
        pairings_z = data["pairings_z"].copy()
        saved_xy = data["raw_xy"].copy()
        saved_z = data["raw_z"].copy()

    def unpack(pairings):
        return [
            [
                (pairings[step, operation, 0], pairings[step, operation, 1])
                for operation in range(pairings.shape[1])
            ]
            for step in range(pairings.shape[0])
        ]

    replayed, _ = _run_flow(
        initial_xy,
        initial_z,
        saved_xy.shape[0] - 1,
        None,
        pairing_plans=(unpack(pairings_xy), unpack(pairings_z)),
    )
    np.testing.assert_array_equal(np.asarray(replayed[0]), saved_xy)
    np.testing.assert_array_equal(np.asarray(replayed[1]), saved_z)
    return replayed


def _block_inputs(case, topology_name, rng):
    kinds = _leaf_kinds(_build_expression(TOPOLOGIES[topology_name]))
    values = np.empty(len(kinds), dtype=np.float64)
    for index, kind in enumerate(kinds):
        magnitude = case["Kxy"] if kind == "xy" else case["Kz"]
        probability = case["pxy"] if kind == "xy" else case["pz"]
        values[index] = magnitude if rng.random() >= probability else -magnitude
    return values


def _write_histograms(path, raw_xy, raw_z, bins):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "step",
                "direction",
                "bin_count",
                "bin_index",
                "normalized_representative",
                "probability",
                "normalized_rms_quantization_error",
            ]
        )
        for step, states in enumerate(zip(raw_xy, raw_z)):
            for direction, state in zip(("Pxy", "Pz"), states):
                scale = float(np.mean(np.abs(state)))
                normalized = state / scale if scale > 0.0 else state.copy()
                for bin_count in bins:
                    histogram, rms_error = _histogram_summary(
                        normalized, bin_count
                    )
                    for index, (value, weight) in enumerate(
                        zip(histogram.values, histogram.weights)
                    ):
                        writer.writerow(
                            [
                                step,
                                direction,
                                bin_count,
                                index,
                                format(float(value), ".17g"),
                                format(float(weight), ".17g"),
                                format(rms_error, ".17g"),
                            ]
                        )


def _trajectory_sensitivity(
    initial_xy, initial_z, plans, pairing_rng, depths, epsilon
):
    direction_rng = pairing_rng
    direction_xy = direction_rng.normal(size=initial_xy.size)
    direction_z = direction_rng.normal(size=initial_z.size)
    direction_xy /= np.linalg.norm(direction_xy)
    direction_z /= np.linalg.norm(direction_z)
    base_scale = max(
        1.0,
        float(np.mean(np.abs(initial_xy))),
        float(np.mean(np.abs(initial_z))),
    )
    delta = epsilon * base_scale
    plus, _ = _run_flow(
        initial_xy + delta * direction_xy,
        initial_z + delta * direction_z,
        max(depths),
        None,
        pairing_plans=plans,
    )
    minus, _ = _run_flow(
        initial_xy - delta * direction_xy,
        initial_z - delta * direction_z,
        max(depths),
        None,
        pairing_plans=plans,
    )
    baseline, _ = _run_flow(
        initial_xy,
        initial_z,
        max(depths),
        None,
        pairing_plans=plans,
    )
    records = []
    for depth in depths:
        raw_derivatives = []
        normalized_derivatives = []
        histogram_distances = []
        for axis in range(2):
            base_state = baseline[axis][depth]
            plus_state = plus[axis][depth]
            minus_state = minus[axis][depth]
            raw_derivatives.append(
                (plus_state - minus_state) / (2.0 * delta)
            )
            base_scale = float(np.mean(np.abs(base_state)))
            plus_scale = float(np.mean(np.abs(plus_state)))
            minus_scale = float(np.mean(np.abs(minus_state)))
            base_norm = (
                base_state / base_scale if base_scale else base_state.copy()
            )
            plus_norm = (
                plus_state / plus_scale if plus_scale else plus_state.copy()
            )
            minus_norm = (
                minus_state / minus_scale if minus_scale else minus_state.copy()
            )
            normalized_derivatives.append(
                (plus_norm - minus_norm) / (2.0 * delta)
            )
            histogram_range = max(
                1.0,
                float(np.max(np.abs(base_norm))),
                float(np.max(np.abs(plus_norm))),
                float(np.max(np.abs(minus_norm))),
            )
            for bin_count in (32, 64, 128):
                edges = np.linspace(
                    -histogram_range, histogram_range, bin_count + 1
                )
                base_mass = np.histogram(base_norm, bins=edges)[0].astype(
                    np.float64
                ) / base_norm.size
                plus_mass = np.histogram(plus_norm, bins=edges)[0].astype(
                    np.float64
                ) / plus_norm.size
                minus_mass = np.histogram(minus_norm, bins=edges)[0].astype(
                    np.float64
                ) / minus_norm.size
                histogram_distances.append(
                    {
                        "direction": "Pxy" if axis == 0 else "Pz",
                        "bin_count": bin_count,
                        "tv_baseline_to_plus": float(
                            0.5 * np.sum(np.abs(base_mass - plus_mass))
                        ),
                        "tv_baseline_to_minus": float(
                            0.5 * np.sum(np.abs(base_mass - minus_mass))
                        ),
                    }
                )
        records.append(
            {
                "depth": int(depth),
                "raw_directional_derivative_rms": float(
                    np.sqrt(
                        np.mean(
                            np.concatenate(raw_derivatives) ** 2
                        )
                    )
                ),
                "normalized_directional_derivative_rms": float(
                    np.sqrt(
                        np.mean(
                            np.concatenate(normalized_derivatives) ** 2
                        )
                    )
                ),
                "normalized_fixed_grid_histogram_tv": histogram_distances,
            }
        )
    return records


def run_realization(
    case,
    realization,
    seed,
    output_dir,
    sample_size,
    steps,
    bins,
    depths,
    inverse_starts,
):
    seed_sequence = np.random.SeedSequence(seed)
    init_seed, pairing_seed, block_seed = seed_sequence.spawn(3)
    init_rng = np.random.default_rng(init_seed)
    pairing_rng = np.random.default_rng(pairing_seed)
    block_rng = np.random.default_rng(block_seed)
    initial_xy = initial_binary_distribution(
        case["Kxy"], case["pxy"], sample_size=sample_size, rng=init_rng
    )
    initial_z = initial_binary_distribution(
        case["Kz"], case["pz"], sample_size=sample_size, rng=init_rng
    )
    (raw_xy, raw_z), plans = _run_flow(
        initial_xy, initial_z, steps, pairing_rng
    )
    normalized_xy, scales_xy = _normalise_trajectory(raw_xy)
    normalized_z, scales_z = _normalise_trajectory(raw_z)
    if any(depth < 0 or depth > steps for depth in depths):
        raise ValueError("requested depth lies outside the simulated trajectory")

    identifier = "{}_r{:02d}".format(case["name"], realization)
    arrays_path = output_dir / "{}.npz".format(identifier)
    pairings_xy = _serialize_pairings(
        plans[0], EXPECTED_OPERATION_COUNTS["Pxy"], steps, sample_size
    )
    pairings_z = _serialize_pairings(
        plans[1], EXPECTED_OPERATION_COUNTS["Pz"], steps, sample_size
    )
    np.savez_compressed(
        arrays_path,
        raw_xy=np.asarray(raw_xy),
        raw_z=np.asarray(raw_z),
        normalized_xy=np.asarray(normalized_xy),
        normalized_z=np.asarray(normalized_z),
        scales_xy=scales_xy,
        scales_z=scales_z,
        pairings_xy=pairings_xy,
        pairings_z=pairings_z,
        initial_xy=initial_xy,
        initial_z=initial_z,
    )
    hist_path = output_dir / "{}_histograms.csv".format(identifier)
    _write_histograms(hist_path, raw_xy, raw_z, bins)

    sensitivity = _trajectory_sensitivity(
        initial_xy,
        initial_z,
        plans,
        np.random.default_rng(np.random.SeedSequence(seed).spawn(4)[3]),
        depths,
        epsilon=1e-5,
    )
    block_reports = {}
    for topology_name in ("Pxy", "Pz"):
        block_values = _block_inputs(case, topology_name, block_rng)
        block_reports[topology_name] = analyze_block(
            topology_name,
            block_values,
            block_rng,
            inverse_starts=inverse_starts,
        )
    return {
        "case": case,
        "realization": int(realization),
        "seed": int(seed),
        "sample_size": int(sample_size),
        "steps": int(steps),
        "depths": [int(depth) for depth in depths],
        "histogram_bin_counts": [int(value) for value in bins],
        "topology_status": "treated as verified per experiment instruction",
        "topology_operation_counts": EXPECTED_OPERATION_COUNTS,
        "trajectory_arrays": str(arrays_path.name),
        "histogram_csv": str(hist_path.name),
        "numeric_diagnostics": _numeric_diagnostics(raw_xy, raw_z),
        "initial_representation_collisions": _representation_collision_checks(
            initial_xy, initial_z, max(bins)
        ),
        "trajectory_sensitivity": sensitivity,
        "block_maps": block_reports,
        "representation_notes": {
            "raw": "finite empirical marginal samples at each RG step",
            "normalized": "each direction divided by its own mean absolute coupling; scale is separately retained",
            "histogram": "normalized samples compressed by signed weighted bins; CSV records representatives and weights",
            "not_a_spatial_configuration": True,
        },
    }


def run_experiment(
    output_dir,
    sample_size=128,
    realizations=2,
    steps=30,
    seed=20261214,
    bins=(32, 64, 128),
    depths=(5, 10, 20, 29, 30),
    inverse_starts=4,
):
    if sample_size < 2:
        raise ValueError("sample_size must be at least 2")
    if realizations < 1 or steps < 1:
        raise ValueError("realizations and steps must be positive")
    if inverse_starts < 1:
        raise ValueError("inverse_starts must be positive")
    output_dir = pathlib.Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    reports = []
    for case_index, case in enumerate(DEFAULT_CASES):
        for realization in range(realizations):
            realization_seed = int(seed + case_index * 100_000 + realization)
            reports.append(
                run_realization(
                    case,
                    realization,
                    realization_seed,
                    output_dir,
                    sample_size,
                    steps,
                    tuple(bins),
                    tuple(depths),
                    inverse_starts,
                )
            )
    manifest = {
        "experiment": "inverse_rg_information_loss",
        "version": 1,
        "seed_base": int(seed),
        "sample_size": int(sample_size),
        "realizations_per_case": int(realizations),
        "rg_steps": int(steps),
        "requested_depths": [int(depth) for depth in depths],
        "histogram_bin_counts": [int(value) for value in bins],
        "jacobian_method": "central finite differences; relative step 1e-6",
        "inverse_method": "bounded damped Gauss-Newton, multistart, one scalar output",
        "absolute_collision_tolerance": 1e-12,
        "noise_model": None,
        "security_or_entropy_claim": False,
        "results": reports,
    }
    manifest_path = output_dir / "report.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=pathlib.Path,
        default=ROOT / "experiments" / "inverse_rg" / "output",
    )
    parser.add_argument("--sample-size", type=int, default=128)
    parser.add_argument("--realizations", type=int, default=2)
    parser.add_argument("--steps", type=int, default=30)
    parser.add_argument("--seed", type=int, default=20261214)
    parser.add_argument("--inverse-starts", type=int, default=4)
    args = parser.parse_args()
    path = run_experiment(
        args.output,
        sample_size=args.sample_size,
        realizations=args.realizations,
        steps=args.steps,
        seed=args.seed,
        inverse_starts=args.inverse_starts,
    )
    print("Wrote {}".format(path))


if __name__ == "__main__":
    main()

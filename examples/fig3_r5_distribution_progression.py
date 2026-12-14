"""Plot RG distribution flows on both sides of the Fig. 3 R5 boundaries."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

from ising_rg import (
    MAX_HISTOGRAMS,
    classify_phase_sink,
    initial_binary_histogram,
    rg_step,
)


MAX_RG_STEPS = 80
GROWTH_THRESHOLD = 1e3
ZERO_THRESHOLD = 1e-8
MIN_SIGN_FRACTION = 1e-3
TAIL_PROBABILITY = 1e-12
SIGNED_LOG_EDGES = np.linspace(-12.0, 12.0, 481)

CASES = (
    {
        "name": "Mixed F",
        "kxy": 2.857142857142857,
        "kz": 1.4285714285714286,
        "pxy": 0.236171875,
        "pz": 0.236171875,
        "expected": "ferromagnetic",
    },
    {
        "name": "Mixed SG",
        "kxy": 2.857142857142857,
        "kz": 1.4285714285714286,
        "pxy": 0.2362109375,
        "pz": 0.2362109375,
        "expected": "spin_glass",
    },
    {
        "name": "Transverse F",
        "kxy": 4.0,
        "kz": 2.0,
        "pxy": 0.358390625,
        "pz": 0.0,
        "expected": "ferromagnetic",
    },
    {
        "name": "Transverse SG",
        "kxy": 4.0,
        "kz": 2.0,
        "pxy": 0.35846875,
        "pz": 0.0,
        "expected": "spin_glass",
    },
)


def _signed_log_values(values):
    return np.sign(values) * np.log10(1.0 + np.abs(values))


def _histogram_row(distribution):
    coordinates = _signed_log_values(distribution.values)
    if np.any(np.abs(coordinates) >= SIGNED_LOG_EDGES[-1]):
        raise RuntimeError("interaction magnitude exceeds the plotted signed-log range")
    return np.histogram(
        coordinates,
        bins=SIGNED_LOG_EDGES,
        weights=distribution.weights,
    )[0]


def _sign_summary(distribution):
    summary = {}
    for sign, mask in (
        ("positive", distribution.values > 0.0),
        ("negative", distribution.values < 0.0),
    ):
        probability = float(np.sum(distribution.weights[mask]))
        mean = (
            float(
                np.sum(np.abs(distribution.values[mask]) * distribution.weights[mask])
                / probability
            )
            if probability > 0.0
            else 0.0
        )
        summary[sign] = (probability, mean)
    return summary


def trace_case(case, *, max_histograms=MAX_HISTOGRAMS, max_steps=MAX_RG_STEPS):
    pxy = initial_binary_histogram(case["kxy"], case["pxy"])
    pz = initial_binary_histogram(case["kz"], case["pz"])
    xy_rows = []
    z_rows = []
    xy_summaries = []
    z_summaries = []

    for step in range(max_steps + 1):
        phase = classify_phase_sink(
            pxy,
            pz,
            growth_threshold=GROWTH_THRESHOLD,
            zero_threshold=ZERO_THRESHOLD,
            min_fraction=MIN_SIGN_FRACTION,
        )
        xy_rows.append(_histogram_row(pxy))
        z_rows.append(_histogram_row(pz))
        xy_summaries.append(_sign_summary(pxy))
        z_summaries.append(_sign_summary(pz))
        if phase is not None:
            if phase != case["expected"]:
                raise RuntimeError(
                    "{} expected {}, but reached {}".format(
                        case["name"], case["expected"], phase
                    )
                )
            return {
                "case": case,
                "phase": phase,
                "sink_step": step,
                "xy_rows": np.asarray(xy_rows),
                "z_rows": np.asarray(z_rows),
                "xy_summaries": xy_summaries,
                "z_summaries": z_summaries,
            }
        if step == max_steps:
            break
        pxy, pz = rg_step(
            pxy,
            pz,
            max_histograms=max_histograms,
            tail_probability=TAIL_PROBABILITY,
        )

    raise RuntimeError(
        "{} remained unresolved after {} RG steps".format(case["name"], max_steps)
    )


def render(traces, output_path):
    figure, axes = plt.subplots(
        len(traces),
        2,
        figsize=(13.0, 10.0),
        sharex=True,
        constrained_layout=True,
    )
    norm = LogNorm(vmin=1e-10, vmax=1.0)
    last_mesh = None
    for row_index, trace in enumerate(traces):
        steps = np.arange(trace["sink_step"] + 1)
        for column, key in enumerate(("xy_rows", "z_rows")):
            axis = axes[row_index, column]
            matrix = np.ma.masked_less_equal(trace[key], 0.0)
            last_mesh = axis.imshow(
                matrix,
                origin="lower",
                aspect="auto",
                interpolation="nearest",
                extent=(
                    SIGNED_LOG_EDGES[0],
                    SIGNED_LOG_EDGES[-1],
                    -0.5,
                    trace["sink_step"] + 0.5,
                ),
                cmap="magma",
                norm=norm,
            )
            distribution = "Pxy" if column == 0 else "Pz"
            axis.set_title(
                "{}: {} (sink at step {})".format(
                    trace["case"]["name"], distribution, trace["sink_step"]
                )
            )
            axis.set_yticks(steps)
            axis.set_ylabel("RG step")
            axis.grid(axis="x", alpha=0.15)

    tick_positions = (-10, -6, -2, 0, 2, 6, 10)
    tick_labels = (
        "-1e10",
        "-1e6",
        "-1e2",
        "0",
        "1e2",
        "1e6",
        "1e10",
    )
    for axis in axes[-1, :]:
        axis.set_xticks(tick_positions)
        axis.set_xticklabels(tick_labels)
        axis.set_xlabel(r"$\mathrm{sgn}(K)\log_{10}(1+|K|)$")
    figure.colorbar(
        last_mesh,
        ax=axes.ravel().tolist(),
        label="Probability mass per signed-log bin",
        shrink=0.86,
    )
    figure.suptitle(
        "Fig. 3 R5 flows from the final F/SG brackets\n"
        "Weighted histograms; 90,000-bin cap; plotted distributions are "
        "probability masses, not the paper's original histograms",
        fontsize=12,
    )
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=180, bbox_inches="tight")
    plt.close(figure)
    print("Saved {}".format(output_path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        default="artifacts/fig3_r5_distribution_progression.png",
        help="PNG destination",
    )
    parser.add_argument("--max-histograms", type=int, default=MAX_HISTOGRAMS)
    parser.add_argument("--max-steps", type=int, default=MAX_RG_STEPS)
    args = parser.parse_args()
    if args.max_histograms < 1:
        parser.error("--max-histograms must be positive")
    if args.max_steps < 1:
        parser.error("--max-steps must be positive")

    traces = []
    for case in CASES:
        print(
            "Tracing {}: Kxy={:.8f}, Kz={:.8f}, pxy={:.9f}, pz={:.9f}".format(
                case["name"],
                case["kxy"],
                case["kz"],
                case["pxy"],
                case["pz"],
            ),
            flush=True,
        )
        trace = trace_case(
            case, max_histograms=args.max_histograms, max_steps=args.max_steps
        )
        traces.append(trace)
        xy = trace["xy_summaries"][-1]
        z = trace["z_summaries"][-1]
        print(
            "  {} sink after {} steps; final xy sign masses (+/-)={:.6g}/{:.6g}; "
            "z sign masses={:.6g}/{:.6g}".format(
                trace["phase"],
                trace["sink_step"],
                xy["positive"][0],
                xy["negative"][0],
                z["positive"][0],
                z["negative"][0],
            ),
            flush=True,
        )

    render(traces, args.output)


if __name__ == "__main__":
    main()

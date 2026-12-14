"""Measure R5 SG distribution stability through 30 deterministic RG steps."""

import argparse
import csv
import math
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


RG_STEPS = 30
GROWTH_THRESHOLD = 1e3
ZERO_THRESHOLD = 1e-8
MIN_SIGN_FRACTION = 1e-3
TAIL_PROBABILITY = 1e-12
PSEUDOCOUNT = 1e-12
METRIC_EDGES = np.linspace(-30.0, 30.0, 601)
MAGNITUDE_EDGES = np.linspace(0.0, 30.0, 601)
MAGNITUDE_STEPS = (29, 30)
SIGNED_PLOT_TAIL_PROBABILITY = 1e-3
SIGNED_PLOT_BINS = 301

CASES = (
    {
        "name": "Mixed SG",
        "kxy": 2.857142857142857,
        "kz": 1.4285714285714286,
        "pxy": 0.2362109375,
        "pz": 0.2362109375,
    },
    {
        "name": "Transverse SG",
        "kxy": 4.0,
        "kz": 2.0,
        "pxy": 0.35846875,
        "pz": 0.0,
    },
)


def _signed_log(values):
    return np.sign(values) * np.log10(1.0 + np.abs(values))


def _binned_distribution(distribution, *, normalize_scale):
    values = distribution.values
    scale = float(np.sum(np.abs(values) * distribution.weights))
    if normalize_scale:
        if scale <= 0.0:
            raise ValueError("cannot normalize a zero-interaction distribution")
        values = values / scale

    coordinates = _signed_log(values)
    if np.any(coordinates < METRIC_EDGES[0]) or np.any(
        coordinates > METRIC_EDGES[-1]
    ):
        raise RuntimeError("distribution lies outside the fixed metric grid")
    masses = np.histogram(
        coordinates,
        bins=METRIC_EDGES,
        weights=distribution.weights,
    )[0]
    masses += PSEUDOCOUNT
    masses /= float(np.sum(masses))
    return masses, scale


def _kl_divergence(first, second):
    return float(np.sum(first * np.log(first / second)))


def _jensen_shannon(first, second):
    midpoint = 0.5 * (first + second)
    return 0.5 * (
        _kl_divergence(first, midpoint) + _kl_divergence(second, midpoint)
    )


def _wasserstein_1d(first, second, edges=METRIC_EDGES):
    cdf_difference = np.cumsum(first - second)[:-1]
    return float(np.sum(np.abs(cdf_difference) * np.diff(edges)[1:]))


def _normalized_magnitude_bins(distribution, *, smooth):
    mean_abs_k = float(
        np.sum(np.abs(distribution.values) * distribution.weights)
        / np.sum(distribution.weights)
    )
    if mean_abs_k <= 0.0:
        raise ValueError("cannot normalize a zero-interaction distribution")
    coordinates = np.log10(1.0 + np.abs(distribution.values) / mean_abs_k)
    if np.any(coordinates > MAGNITUDE_EDGES[-1]):
        raise RuntimeError("normalized magnitudes exceed the fixed metric grid")
    masses = np.histogram(
        coordinates,
        bins=MAGNITUDE_EDGES,
        weights=distribution.weights,
    )[0]
    if smooth:
        masses += PSEUDOCOUNT
    masses /= float(np.sum(masses))
    return masses, mean_abs_k


def _weighted_quantile(values, weights, quantile):
    order = np.argsort(values)
    sorted_values = values[order]
    cumulative = np.cumsum(weights[order]) / float(np.sum(weights))
    index = min(int(np.searchsorted(cumulative, quantile, side="left")), len(values) - 1)
    return float(sorted_values[index])


def _gaussian_fit(values, weights, edges):
    normalized_weights = weights / float(np.sum(weights))
    mean = float(np.sum(values * normalized_weights))
    centered = values - mean
    variance = float(np.sum(centered**2 * normalized_weights))
    sigma = math.sqrt(variance)
    if sigma <= 0.0:
        raise ValueError("cannot fit a Gaussian to a zero-width distribution")

    skewness = float(
        np.sum(centered**3 * normalized_weights) / sigma**3
    )
    excess_kurtosis = float(
        np.sum(centered**4 * normalized_weights) / variance**2 - 3.0
    )
    empirical_bins = np.histogram(values, bins=edges, weights=normalized_weights)[0]
    empirical = np.concatenate(
        (
            [np.sum(normalized_weights[values < edges[0]])],
            empirical_bins,
            [np.sum(normalized_weights[values > edges[-1]])],
        )
    )

    normal_cdf = np.array(
        [
            0.5
            * (
                1.0
                + math.erf((edge - mean) / (sigma * math.sqrt(2.0)))
            )
            for edge in edges
        ]
    )
    gaussian = np.concatenate(
        ([normal_cdf[0]], np.diff(normal_cdf), [1.0 - normal_cdf[-1]])
    )
    outside_mass = float(empirical[0] + empirical[-1])
    empirical += PSEUDOCOUNT
    gaussian += PSEUDOCOUNT
    empirical /= float(np.sum(empirical))
    gaussian /= float(np.sum(gaussian))
    return {
        "mean": mean,
        "sigma": sigma,
        "skewness": skewness,
        "excess_kurtosis": excess_kurtosis,
        "empirical": empirical,
        "gaussian": gaussian,
        "js_to_gaussian": _jensen_shannon(empirical, gaussian),
        "outside_mass": outside_mass,
    }


def _distribution_summary(distribution):
    result = {}
    for sign, mask in (
        ("positive", distribution.values > 0.0),
        ("negative", distribution.values < 0.0),
    ):
        mass = float(np.sum(distribution.weights[mask]))
        mean = (
            float(
                np.sum(np.abs(distribution.values[mask]) * distribution.weights[mask])
                / mass
            )
            if mass > 0.0
            else 0.0
        )
        result[sign] = (mass, mean)
    return result


def _record_row(case_name, step, phase, scale_xy, scale_z, xy_summary, z_summary):
    return {
        "case": case_name,
        "step": step,
        "phase": phase or "transient",
        "mean_abs_xy": scale_xy,
        "mean_abs_z": scale_z,
        "xy_positive_mass": xy_summary["positive"][0],
        "xy_negative_mass": xy_summary["negative"][0],
        "xy_positive_mean_abs": xy_summary["positive"][1],
        "xy_negative_mean_abs": xy_summary["negative"][1],
        "z_positive_mass": z_summary["positive"][0],
        "z_negative_mass": z_summary["negative"][0],
        "z_positive_mean_abs": z_summary["positive"][1],
        "z_negative_mean_abs": z_summary["negative"][1],
    }


def trace_case(case, *, max_histograms=MAX_HISTOGRAMS):
    pxy = initial_binary_histogram(case["kxy"], case["pxy"])
    pz = initial_binary_histogram(case["kz"], case["pz"])
    rows = []
    normalized_xy = []
    normalized_z = []
    raw_xy = []
    raw_z = []
    shape_xy = []
    shape_z = []
    magnitude_xy = []
    magnitude_z = []
    magnitude_snapshots = {}

    for step in range(RG_STEPS + 1):
        phase = classify_phase_sink(
            pxy,
            pz,
            growth_threshold=GROWTH_THRESHOLD,
            zero_threshold=ZERO_THRESHOLD,
            min_fraction=MIN_SIGN_FRACTION,
        )
        raw_xy_bins, _ = _binned_distribution(pxy, normalize_scale=False)
        raw_z_bins, _ = _binned_distribution(pz, normalize_scale=False)
        shape_xy_bins, scale_xy = _binned_distribution(pxy, normalize_scale=True)
        shape_z_bins, scale_z = _binned_distribution(pz, normalize_scale=True)

        raw_xy.append(raw_xy_bins)
        raw_z.append(raw_z_bins)
        normalized_xy.append(shape_xy_bins)
        normalized_z.append(shape_z_bins)
        shape_xy.append(np.histogram(
            _signed_log(pxy.values / scale_xy),
            bins=METRIC_EDGES,
            weights=pxy.weights,
        )[0])
        shape_z.append(np.histogram(
            _signed_log(pz.values / scale_z),
            bins=METRIC_EDGES,
            weights=pz.weights,
        )[0])
        magnitude_xy_bins, _ = _normalized_magnitude_bins(pxy, smooth=True)
        magnitude_z_bins, _ = _normalized_magnitude_bins(pz, smooth=True)
        magnitude_xy.append(magnitude_xy_bins)
        magnitude_z.append(magnitude_z_bins)
        rows.append(
            _record_row(
                case["name"],
                step,
                phase,
                scale_xy,
                scale_z,
                _distribution_summary(pxy),
                _distribution_summary(pz),
            )
        )
        if step in MAGNITUDE_STEPS:
            magnitude_snapshots[step] = {"xy": pxy, "z": pz}

        if step < RG_STEPS:
            pxy, pz = rg_step(
                pxy,
                pz,
                max_histograms=max_histograms,
                tail_probability=TAIL_PROBABILITY,
            )
            if step % 5 == 4:
                print(
                    "{}: completed RG step {}".format(case["name"], step + 1),
                    flush=True,
                )

    if rows[-1]["phase"] != "spin_glass":
        raise RuntimeError(
            "{} did not reach the SG sink at step 30 (phase={})".format(
                case["name"], rows[-1]["phase"]
            )
        )

    metrics = []
    for step in range(1, RG_STEPS + 1):
        row = {
            "case": case["name"],
            "step": step,
            "raw_kl_xy": _kl_divergence(raw_xy[step], raw_xy[step - 1]),
            "raw_kl_z": _kl_divergence(raw_z[step], raw_z[step - 1]),
            "shape_kl_xy": _kl_divergence(
                normalized_xy[step], normalized_xy[step - 1]
            ),
            "shape_kl_z": _kl_divergence(
                normalized_z[step], normalized_z[step - 1]
            ),
            "shape_js_xy": _jensen_shannon(
                normalized_xy[step], normalized_xy[step - 1]
            ),
            "shape_js_z": _jensen_shannon(
                normalized_z[step], normalized_z[step - 1]
            ),
            "shape_w1_xy": _wasserstein_1d(
                normalized_xy[step], normalized_xy[step - 1]
            ),
            "shape_w1_z": _wasserstein_1d(
                normalized_z[step], normalized_z[step - 1]
            ),
            "xy_z_shape_js": _jensen_shannon(
                normalized_xy[step], normalized_z[step]
            ),
            "normalized_abs_kl_xy": _kl_divergence(
                magnitude_xy[step], magnitude_xy[step - 1]
            ),
            "normalized_abs_kl_z": _kl_divergence(
                magnitude_z[step], magnitude_z[step - 1]
            ),
            "normalized_abs_js_xy": _jensen_shannon(
                magnitude_xy[step], magnitude_xy[step - 1]
            ),
            "normalized_abs_js_z": _jensen_shannon(
                magnitude_z[step], magnitude_z[step - 1]
            ),
            "normalized_abs_w1_xy": _wasserstein_1d(
                magnitude_xy[step], magnitude_xy[step - 1], MAGNITUDE_EDGES
            ),
            "normalized_abs_w1_z": _wasserstein_1d(
                magnitude_z[step], magnitude_z[step - 1], MAGNITUDE_EDGES
            ),
        }
        metrics.append(row)

    return {
        "case": case,
        "rows": rows,
        "metrics": metrics,
        "shape_xy": np.asarray(shape_xy),
        "shape_z": np.asarray(shape_z),
        "magnitude_snapshots": magnitude_snapshots,
    }


def _save_csv(traces, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(traces[0]["metrics"][0])
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        for trace in traces:
            writer.writerows(trace["metrics"])
    fields = list(traces[0]["rows"][0])
    step_path = path.with_name(path.stem + "_step_summaries.csv")
    with step_path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        for trace in traces:
            writer.writerows(trace["rows"])
    print("Saved {}".format(path))
    print("Saved {}".format(step_path))


def _save_distribution_plot(traces, path):
    figure, axes = plt.subplots(
        len(traces), 2, figsize=(12.0, 7.0), sharex=True, constrained_layout=True
    )
    norm = LogNorm(vmin=1e-10, vmax=1.0)
    mesh = None
    for row_index, trace in enumerate(traces):
        for column, key in enumerate(("shape_xy", "shape_z")):
            matrix = np.ma.masked_less_equal(trace[key], 0.0)
            axis = axes[row_index, column]
            mesh = axis.imshow(
                matrix,
                origin="lower",
                aspect="auto",
                interpolation="nearest",
                extent=(
                    METRIC_EDGES[0],
                    METRIC_EDGES[-1],
                    -0.5,
                    RG_STEPS + 0.5,
                ),
                cmap="magma",
                norm=norm,
            )
            axis.set_title(
                "{} {}".format(
                    trace["case"]["name"], "Pxy" if column == 0 else "Pz"
                )
            )
            axis.set_ylabel("RG step")
            axis.set_yticks((0, 5, 10, 15, 20, 25, 30))
    for axis in axes[-1, :]:
        axis.set_xlabel(
            r"$\mathrm{sgn}(\kappa)\log_{10}(1+|\kappa|),\quad"
            r"\kappa=K/\langle|K|\rangle$"
        )
    figure.colorbar(
        mesh,
        ax=axes.ravel().tolist(),
        label="Probability mass per normalized signed-log bin",
        shrink=0.9,
    )
    figure.suptitle(
        "R5 SG normalized distribution shapes through 30 RG steps\n"
        "Normalization removes the SG runaway in the overall coupling scale",
        fontsize=12,
    )
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(figure)
    print("Saved {}".format(path))


def _save_metric_plot(traces, path):
    figure, axes = plt.subplots(2, 2, figsize=(12.0, 8.0), constrained_layout=True)
    for row_index, trace in enumerate(traces):
        metrics = trace["metrics"]
        steps = np.array([row["step"] for row in metrics])
        axis = axes[row_index, 0]
        for key, label, style in (
            ("raw_kl_xy", "Raw KL Pxy", "-"),
            ("raw_kl_z", "Raw KL Pz", "--"),
        ):
            axis.semilogy(
                steps, [row[key] for row in metrics], linestyle=style, label=label
            )
        axis.set_title("{}: raw-distribution KL".format(trace["case"]["name"]))
        axis.set_ylabel(r"$D_{KL}(P_n\Vert P_{n-1})$")
        axis.grid(alpha=0.25)
        axis.legend(fontsize=8)

        axis = axes[row_index, 1]
        w1_axis = axis.twinx()
        for key, label, style in (
            ("shape_kl_xy", "Shape KL Pxy", "-"),
            ("shape_kl_z", "Shape KL Pz", "--"),
            ("shape_js_xy", "Shape JS Pxy", ":"),
            ("shape_js_z", "Shape JS Pz", "-."),
            ("xy_z_shape_js", "Pxy vs Pz shape JS", (0, (1, 1))),
        ):
            axis.semilogy(
                steps, [row[key] for row in metrics], linestyle=style, label=label
            )
        for key, label, style in (
            ("shape_w1_xy", "Shape W1 Pxy", "-"),
            ("shape_w1_z", "Shape W1 Pz", "--"),
        ):
            w1_axis.plot(
                steps,
                [row[key] for row in metrics],
                linestyle=style,
                alpha=0.65,
                label=label,
            )
        axis.set_title("{}: scale-normalized shape metrics".format(trace["case"]["name"]))
        axis.set_ylabel("KL / JS (nats)")
        w1_axis.set_ylabel("Wasserstein-1 in signed-log units")
        axis.grid(alpha=0.25)
        lines, labels = axis.get_legend_handles_labels()
        more_lines, more_labels = w1_axis.get_legend_handles_labels()
        axis.legend(lines + more_lines, labels + more_labels, fontsize=7, loc="best")

    for axis in axes[-1, :]:
        axis.set_xlabel("RG step n (comparison n vs n-1)")
    figure.suptitle(
        "R5 SG invariance diagnostics through 30 RG steps\n"
        "KL/JS use smoothed common-bin signed-log histograms; shape metrics "
        "normalize each distribution by its mean |K|",
        fontsize=12,
    )
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(figure)
    print("Saved {}".format(path))


def _save_normalized_magnitude_overlays(traces, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    centers = 0.5 * (MAGNITUDE_EDGES[:-1] + MAGNITUDE_EDGES[1:])

    for trace in traces:
        figure, axes = plt.subplots(1, 2, figsize=(12.0, 4.5), constrained_layout=True)
        for axis, key, label in (
            (axes[0], "xy", r"$P_{xy}(|K|)$"),
            (axes[1], "z", r"$P_z(|K|)$"),
        ):
            plotted_range = []
            for step in MAGNITUDE_STEPS:
                distribution = trace["magnitude_snapshots"][step][key]
                masses, mean_abs_k = _normalized_magnitude_bins(
                    distribution, smooth=False
                )
                positive = masses > 0.0
                visible_tail = masses >= 1e-12
                if np.any(visible_tail):
                    plotted_range.append(float(centers[visible_tail][-1]))
                axis.plot(
                    centers[positive],
                    masses[positive],
                    drawstyle="steps-mid",
                    linestyle="-" if step == 29 else "--",
                    label="Step {} (mean |K|={:.4g})".format(step, mean_abs_k),
                )
            axis.set_yscale("log")
            axis.set_xlim(
                MAGNITUDE_EDGES[0],
                min(MAGNITUDE_EDGES[-1], max(plotted_range, default=1.0) + 0.25),
            )
            axis.set_xlabel(r"$\log_{10}(1+|K|/\langle|K|\rangle)$")
            axis.set_ylabel("Probability mass per log bin")
            axis.set_title(label)
            axis.grid(alpha=0.25, which="both")
            axis.legend(fontsize=8)

        figure.suptitle(
            "{}: |K| distributions at RG steps 29 and 30".format(
                trace["case"]["name"]
            )
        )
        filename = trace["case"]["name"].lower().replace(" ", "_")
        path = output_dir / "fig3_r5_{}_normalized_absK_overlay.png".format(filename)
        figure.savefig(path, dpi=180, bbox_inches="tight")
        plt.close(figure)
        print("Saved {}".format(path))


def _save_normalized_magnitude_metric_plot(traces, path):
    figure, axes = plt.subplots(2, 2, figsize=(12.0, 8.0), constrained_layout=True)
    for row_index, trace in enumerate(traces):
        metrics = trace["metrics"]
        steps = np.array([row["step"] for row in metrics])
        for column, (title, ylabel) in enumerate(
            (
                ("Adjacent-step KL and JS", "Divergence (nats)"),
                ("Adjacent-step Wasserstein-1", "Distance in normalized log-magnitude units"),
            )
        ):
            axis = axes[row_index, column]
            if column == 0:
                axis.semilogy(
                    steps,
                    [row["normalized_abs_kl_xy"] for row in metrics],
                    label="KL Pxy",
                )
                axis.semilogy(
                    steps,
                    [row["normalized_abs_kl_z"] for row in metrics],
                    linestyle="--", label="KL Pz",
                )
                axis.semilogy(
                    steps,
                    [row["normalized_abs_js_xy"] for row in metrics],
                    linestyle=":", label="JS Pxy",
                )
                axis.semilogy(
                    steps,
                    [row["normalized_abs_js_z"] for row in metrics],
                    linestyle="-.", label="JS Pz",
                )
            else:
                axis.plot(
                    steps,
                    [row["normalized_abs_w1_xy"] for row in metrics],
                    label="Pxy",
                )
                axis.plot(
                    steps,
                    [row["normalized_abs_w1_z"] for row in metrics],
                    linestyle="--",
                    label="Pz",
                )
            axis.set_title("{}: {}".format(trace["case"]["name"], title))
            axis.set_ylabel(ylabel)
            axis.set_xlabel("RG step n (comparison n vs n-1)")
            axis.grid(alpha=0.25, which="both")
            axis.legend()
    figure.suptitle(
        "R5 SG |K| distributions normalized by each step's mean |K|\n"
        "KL, JS, and W1 compare adjacent steps on common log-magnitude bins",
        fontsize=12,
    )
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(figure)
    print("Saved {}".format(path))


def _save_signed_gaussian_plots(traces, output_dir, summary_csv):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    summaries = []

    for trace in traces:
        figure, axes = plt.subplots(
            1, 2, figsize=(12.0, 4.8), constrained_layout=True
        )
        for axis, key, label in (
            (axes[0], "xy", r"$P_{xy}$"),
            (axes[1], "z", r"$P_z$"),
        ):
            normalized = {}
            for step in MAGNITUDE_STEPS:
                distribution = trace["magnitude_snapshots"][step][key]
                mean_abs_k = float(
                    np.sum(np.abs(distribution.values) * distribution.weights)
                    / np.sum(distribution.weights)
                )
                normalized[step] = (
                    distribution.values / mean_abs_k,
                    distribution.weights,
                )
            limit = max(
                _weighted_quantile(
                    np.abs(values),
                    weights,
                    1.0 - SIGNED_PLOT_TAIL_PROBABILITY,
                )
                for values, weights in normalized.values()
            )
            limit = max(float(limit), 1e-6)
            edges = np.linspace(-limit, limit, SIGNED_PLOT_BINS)
            centers = 0.5 * (edges[:-1] + edges[1:])

            for step in MAGNITUDE_STEPS:
                values, weights = normalized[step]
                fit = _gaussian_fit(values, weights, edges)
                empirical = fit["empirical"][1:-1]
                gaussian = fit["gaussian"][1:-1]
                empirical_color = "tab:blue" if step == 29 else "tab:orange"
                gaussian_color = "tab:green" if step == 29 else "tab:purple"
                for series, color, linestyle, label_suffix in (
                    (empirical, empirical_color, "-", "RG"),
                    (
                        gaussian,
                        gaussian_color,
                        "--" if step == 29 else "-.",
                        "Gaussian",
                    ),
                ):
                    visible = series > 0.0
                    axis.plot(
                        centers[visible],
                        series[visible],
                        color=color,
                        linestyle=linestyle,
                        drawstyle="steps-mid" if label_suffix == "RG" else "default",
                        label="{} {} (JS={:.3g})".format(
                            label_suffix, step, fit["js_to_gaussian"]
                        )
                        if label_suffix == "Gaussian"
                        else "{} {}".format(label_suffix, step),
                    )

                summaries.append(
                    {
                        "case": trace["case"]["name"],
                        "direction": key,
                        "step": step,
                        "mean_normalized_K": fit["mean"],
                        "sigma_normalized_K": fit["sigma"],
                        "skewness": fit["skewness"],
                        "excess_kurtosis": fit["excess_kurtosis"],
                        "js_to_fitted_gaussian": fit["js_to_gaussian"],
                        "plot_limit_abs_normalized_K": limit,
                        "empirical_mass_outside_plot": fit["outside_mass"],
                    }
                )

            axis.axvline(0.0, color="black", linewidth=0.7, alpha=0.5)
            axis.set_xlim(-limit, limit)
            axis.set_yscale("log")
            axis.set_xlabel(r"$K/\langle|K|\rangle$")
            axis.set_ylabel("Probability mass per linear bin")
            axis.set_title("{} (central {:.1f}% shown)".format(label, 100 * (1 - SIGNED_PLOT_TAIL_PROBABILITY)))
            axis.grid(alpha=0.25, which="both")
            axis.legend(fontsize=7)

        figure.suptitle(
            "{}: signed normalized distributions and Gaussian fits "
            "(steps 29 and 30)".format(trace["case"]["name"])
        )
        filename = trace["case"]["name"].lower().replace(" ", "_")
        path = output_dir / "fig3_r5_{}_signed_normalized_gaussian.png".format(
            filename
        )
        figure.savefig(path, dpi=180, bbox_inches="tight")
        plt.close(figure)
        print("Saved {}".format(path))

    summary_csv = Path(summary_csv)
    summary_csv.parent.mkdir(parents=True, exist_ok=True)
    with summary_csv.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)
    print("Saved {}".format(summary_csv))
    for row in summaries:
        print(
            "{case} {direction} step {step}: mean={mean_normalized_K:.4g} "
            "sigma={sigma_normalized_K:.4g} skew={skewness:.4g} "
            "excess-kurtosis={excess_kurtosis:.4g} "
            "JS-to-Gaussian={js_to_fitted_gaussian:.4g}".format(**row)
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-histograms", type=int, default=MAX_HISTOGRAMS)
    parser.add_argument("--metric-csv", default="results/fig3_r5_sg_stability.csv")
    parser.add_argument(
        "--distribution-plot",
        default="artifacts/fig3_r5_sg_normalized_distributions.png",
    )
    parser.add_argument("--metric-plot", default="artifacts/fig3_r5_sg_metrics.png")
    parser.add_argument(
        "--magnitude-plot-dir",
        default="artifacts",
        help="directory for separate normalized step-29/30 |K| overlays",
    )
    parser.add_argument(
        "--normalized-magnitude-metric-plot",
        default="artifacts/fig3_r5_sg_normalized_absK_metrics.png",
    )
    parser.add_argument(
        "--signed-linear-plot-dir",
        default="artifacts",
        help="directory for signed K/<|K|> plots with Gaussian fits",
    )
    parser.add_argument(
        "--gaussian-fit-csv",
        default="results/fig3_r5_sg_gaussian_fit.csv",
    )
    args = parser.parse_args()
    if args.max_histograms < 1:
        parser.error("--max-histograms must be positive")

    traces = []
    for case in CASES:
        print(
            "Tracing {} for {} steps (Kxy={:.8f}, Kz={:.8f}, "
            "pxy={:.9f}, pz={:.9f})".format(
                case["name"],
                RG_STEPS,
                case["kxy"],
                case["kz"],
                case["pxy"],
                case["pz"],
            ),
            flush=True,
        )
        trace = trace_case(case, max_histograms=args.max_histograms)
        traces.append(trace)
        last = trace["rows"][-1]
        print(
            "  step 30 phase={}; mean|K| xy={:.6g}, z={:.6g}; "
            "sign masses xy={:.6g}/{:.6g}, z={:.6g}/{:.6g}".format(
                last["phase"],
                last["mean_abs_xy"],
                last["mean_abs_z"],
                last["xy_positive_mass"],
                last["xy_negative_mass"],
                last["z_positive_mass"],
                last["z_negative_mass"],
            ),
            flush=True,
        )

    _save_csv(traces, args.metric_csv)
    _save_distribution_plot(traces, args.distribution_plot)
    _save_metric_plot(traces, args.metric_plot)
    _save_normalized_magnitude_overlays(traces, args.magnitude_plot_dir)
    _save_normalized_magnitude_metric_plot(
        traces, args.normalized_magnitude_metric_plot
    )
    _save_signed_gaussian_plots(
        traces, args.signed_linear_plot_dir, args.gaussian_fit_csv
    )
    for trace in traces:
        print("\n{} final 5 metric steps:".format(trace["case"]["name"]))
        for row in trace["metrics"][-5:]:
            print(
                "step={step:2d} rawKLxy={raw_kl_xy:.4g} rawKLz={raw_kl_z:.4g} "
                "shapeKLxy={shape_kl_xy:.4g} shapeKLz={shape_kl_z:.4g} "
                "JSxy={shape_js_xy:.4g} JSz={shape_js_z:.4g} "
                "W1xy={shape_w1_xy:.4g} W1z={shape_w1_z:.4g} "
                "crossJS={xy_z_shape_js:.4g}".format(**row)
            )
            print(
                "  normalized-|K|: KL={normalized_abs_kl_xy:.4g}/"
                "{normalized_abs_kl_z:.4g}, JS={normalized_abs_js_xy:.4g}/"
                "{normalized_abs_js_z:.4g}, W1={normalized_abs_w1_xy:.4g}/"
                "{normalized_abs_w1_z:.4g}".format(**row)
            )


if __name__ == "__main__":
    main()

"""Render a coarse, sampled-RG reconstruction of the top-left Fig. 5 panel."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from ising_rg import (
    flow_to_sink,
    initial_binary_distribution,
    nishimori_probability,
)


PHASE_CODES = {
    "ferromagnetic": 0,
    "spin_glass": 1,
    "paramagnetic": 2,
}
PHASE_NAMES = ("Ferro", "Spin glass", "Paramagnetic", "Unresolved")
PHASE_COLORS = ("#4C78A8", "#E0B64B", "#D9D9D9", "#FFFFFF")


def phase_at(kz, pz_bad, *, sample_size, seed):
    kxy = kz / 2.0
    pxy_bad = nishimori_probability(kxy, branch="plus")
    initial_rng = np.random.default_rng(seed)
    pxy = initial_binary_distribution(
        kxy, pxy_bad, sample_size=sample_size, rng=initial_rng
    )
    pz = initial_binary_distribution(
        kz, pz_bad, sample_size=sample_size, rng=initial_rng
    )
    phase, _, _, _ = flow_to_sink(
        pxy,
        pz,
        rng=np.random.default_rng(seed + 1),
        sample_size=sample_size,
        max_steps=60,
        growth_threshold=1e3,
        zero_threshold=1e-8,
        min_fraction=1e-3,
    )
    return phase


def render(output_path, *, sample_size=2048, grid_points=21):
    pz_values = np.linspace(0.0, 0.5, grid_points)
    inverse_kz_values = np.linspace(0.25, 4.0, grid_points)
    phase_grid = np.full(
        (grid_points, grid_points), 3, dtype=np.int8
    )

    for row, inverse_kz in enumerate(inverse_kz_values):
        kz = 1.0 / inverse_kz
        for column, pz_bad in enumerate(pz_values):
            phase = phase_at(
                kz,
                pz_bad,
                sample_size=sample_size,
                seed=20261209,
            )
            phase_grid[row, column] = PHASE_CODES.get(phase, 3)

    figure, axis = plt.subplots(figsize=(8.0, 6.0), constrained_layout=True)
    cmap = ListedColormap(PHASE_COLORS)
    axis.imshow(
        phase_grid,
        origin="lower",
        aspect="auto",
        extent=(0.0, 0.5, 0.25, 4.0),
        interpolation="nearest",
        cmap=cmap,
        vmin=-0.5,
        vmax=3.5,
    )

    inverse_kz_line = np.linspace(0.25, 4.0, 400)
    kz_line = 1.0 / inverse_kz_line
    pz_nishimori = np.array(
        [nishimori_probability(value, branch="plus") for value in kz_line]
    )
    axis.plot(
        pz_nishimori,
        inverse_kz_line,
        linestyle="--",
        color="#168A45",
        linewidth=2.0,
        label="Pz Nishimori line",
    )

    estimate_kz = 0.806875
    estimate_pz = 0.16606863
    axis.scatter(
        [estimate_pz],
        [1.0 / estimate_kz],
        marker="*",
        s=180,
        color="#D62728",
        edgecolor="black",
        linewidth=0.7,
        zorder=5,
        label="90k-sample boundary estimate",
    )

    axis.set(
        xlim=(0.0, 0.5),
        ylim=(0.25, 4.0),
        xlabel=r"$p_z$",
        ylabel=r"$1/K_z$",
        title="Top-left Fig. 5 reconstruction: $K_z/K_{xy}=2$",
    )
    axis.text(
        0.02,
        0.98,
        r"$p_{xy}$ on plus Nishimori branch",
        transform=axis.transAxes,
        ha="left",
        va="top",
        fontsize=10,
    )
    phase_patches = [
        Patch(facecolor=PHASE_COLORS[index], edgecolor="#555555", label=name)
        for index, name in enumerate(PHASE_NAMES)
    ]
    phase_legend = axis.legend(
        handles=phase_patches, loc="upper right", framealpha=0.95
    )
    axis.add_artist(phase_legend)
    line_handle = plt.Line2D(
        [], [], color="#168A45", linestyle="--", linewidth=2, label="Pz Nishimori"
    )
    point_handle = plt.Line2D(
        [],
        [],
        color="#D62728",
        marker="*",
        linestyle="None",
        markersize=12,
        markeredgecolor="black",
        label="90k boundary estimate",
    )
    axis.add_artist(axis.legend(handles=[line_handle, point_handle], loc="center right"))
    figure.text(
        0.01,
        0.005,
        "Empirical RG grid: N={}, {}x{}; unresolved cells are left blank. "
        "Coarse and seed/threshold-sensitive; not the paper's histogram data.".format(
            sample_size, grid_points, grid_points
        ),
        fontsize=8,
        color="#444444",
    )

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=180)
    plt.close(figure)
    print("Saved {}".format(output_path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        default="artifacts/fig5_top_left_recreated.png",
        help="PNG destination (default: artifacts/fig5_top_left_recreated.png)",
    )
    parser.add_argument("--sample-size", type=int, default=2048)
    parser.add_argument("--grid-points", type=int, default=21)
    args = parser.parse_args()
    if args.grid_points < 2:
        parser.error("--grid-points must be at least 2")
    render(
        args.output,
        sample_size=args.sample_size,
        grid_points=args.grid_points,
    )


if __name__ == "__main__":
    main()

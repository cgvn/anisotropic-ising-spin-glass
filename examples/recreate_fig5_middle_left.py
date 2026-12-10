"""Recreate the isotropic middle-left panel of the 2008 paper's Fig. 5."""

import argparse
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from ising_rg import (
    MAX_HISTOGRAMS,
    flow_to_sink,
    initial_binary_histogram,
    nishimori_probability,
)


PHASE_CODES = {
    "ferromagnetic": 0,
    "spin_glass": 1,
    "paramagnetic": 2,
}
PHASE_NAMES = ("Ferromagnetic", "Spin glass", "Paramagnetic", "Unresolved")
PHASE_COLORS = ("#4C78A8", "#E0B64B", "#D9D9D9", "#FFFFFF")


def phase_at(inverse_kz, pz_bad):
    kz = 1.0 / inverse_kz
    pxy_bad = nishimori_probability(kz, branch="plus")
    pxy = initial_binary_histogram(kz, pxy_bad)
    pz = initial_binary_histogram(kz, pz_bad)
    phase, _, _, _ = flow_to_sink(
        pxy,
        pz,
        max_steps=80,
        max_histograms=MAX_HISTOGRAMS,
        growth_threshold=1e3,
        zero_threshold=1e-8,
        min_fraction=1e-3,
    )
    return phase


def render(output_path, *, grid_points=19):
    if grid_points < 2:
        raise ValueError("grid_points must be at least 2")

    pz_values = np.linspace(0.0, 0.5, grid_points)
    inverse_kz_values = np.linspace(0.15, 6.0, grid_points)
    phase_grid = np.full((grid_points, grid_points), 3, dtype=np.int8)

    for row, inverse_kz in enumerate(inverse_kz_values):
        for column, pz_bad in enumerate(pz_values):
            phase = phase_at(inverse_kz, pz_bad)
            phase_grid[row, column] = PHASE_CODES.get(phase, 3)

    figure, axis = plt.subplots(figsize=(7.0, 7.0), constrained_layout=True)
    cmap = ListedColormap(PHASE_COLORS)
    dx = pz_values[1] - pz_values[0]
    dy = inverse_kz_values[1] - inverse_kz_values[0]
    axis.imshow(
        phase_grid,
        origin="lower",
        aspect="auto",
        extent=(
            pz_values[0] - dx / 2.0,
            pz_values[-1] + dx / 2.0,
            inverse_kz_values[0] - dy / 2.0,
            inverse_kz_values[-1] + dy / 2.0,
        ),
        interpolation="nearest",
        cmap=cmap,
        vmin=-0.5,
        vmax=3.5,
    )

    inverse_kz_line = np.linspace(0.15, 6.0, 500)
    pz_nishimori = np.array(
        [
            nishimori_probability(1.0 / value, branch="plus")
            for value in inverse_kz_line
        ]
    )
    axis.plot(
        pz_nishimori,
        inverse_kz_line,
        linestyle="--",
        color="#168A45",
        linewidth=2.0,
        label="Pz Nishimori line",
    )

    parent_p = 0.2473
    parent_inverse_k = 1.7973
    axis.scatter(
        [parent_p],
        [parent_inverse_k],
        marker="*",
        s=150,
        color="#D62728",
        edgecolor="black",
        linewidth=0.7,
        zorder=5,
        label="Parent hybrid-lattice MPT",
    )

    axis.set(
        xlim=(0.0, 0.5),
        ylim=(0.0, 6.0),
        xlabel=r"$p_z$",
        ylabel=r"$1/K_z$",
        title=r"Fig. 5 middle-left reconstruction: $K_z/K_{xy}=1$",
    )
    axis.text(
        0.02,
        0.98,
        r"$P_{xy}$ on plus Nishimori branch",
        transform=axis.transAxes,
        ha="left",
        va="top",
        fontsize=10,
    )
    patches = [
        Patch(facecolor=color, edgecolor="#555555", label=name)
        for color, name in zip(PHASE_COLORS, PHASE_NAMES)
    ]
    phase_legend = axis.legend(handles=patches, loc="upper right", framealpha=0.95)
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
        markersize=11,
        markeredgecolor="black",
        label="Parent hybrid-lattice MPT",
    )
    axis.add_artist(axis.legend(handles=[line_handle, point_handle], loc="center right"))

    counts = Counter(phase_grid.ravel().tolist())
    figure.text(
        0.01,
        0.005,
        "Weighted signed histograms; cap={}; grid={}x{}. "
        "Unresolved/other sinks are white; finite-grid reconstruction.".format(
            MAX_HISTOGRAMS, grid_points, grid_points
        ),
        fontsize=8,
        color="#444444",
    )
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=180)
    plt.close(figure)
    print("Saved {}".format(output_path))
    for code, name in enumerate(PHASE_NAMES):
        print("{}: {}".format(name, counts.get(code, 0)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        default="artifacts/fig5_middle_left_isotropic.png",
        help="PNG destination",
    )
    parser.add_argument("--grid-points", type=int, default=19)
    args = parser.parse_args()
    try:
        render(args.output, grid_points=args.grid_points)
    except ValueError as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()

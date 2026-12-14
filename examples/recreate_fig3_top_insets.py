"""Search the Fig. 3 top-inset F/SG boundaries at fixed temperatures.

The paper's transition concentrations are digitized from its plotted vector
curves for comparison. Searches use deterministic weighted histograms, not
the paper's unavailable original histogram data.
"""

import argparse
from dataclasses import dataclass

from ising_rg import (
    MAX_HISTOGRAMS,
    flow_to_sink,
    initial_binary_histogram,
)


ZERO_TEMPERATURE_KXY = 100_000.0
BISECTION_STEPS = 8
MAX_RG_STEPS = 80
ZERO_THRESHOLD = 1e-8
MIN_SIGN_FRACTION = 1e-3


@dataclass(frozen=True)
class Panel:
    key: str
    title: str
    p_low: float
    p_high: float
    max_inverse_kxy: float
    paper_p: tuple
    isotropically_mixed: bool


PANELS = {
    "mixed": Panel(
        key="mixed",
        title="isotropically mixed",
        p_low=0.230,
        p_high=0.240,
        max_inverse_kxy=0.70,
        paper_p=(
            0.232814,
            0.233457,
            0.234123,
            0.234792,
            0.235361,
            0.235914,
            0.236447,
            0.236946,
            0.237396,
            0.237832,
            0.238259,
        ),
        isotropically_mixed=True,
    ),
    "transverse": Panel(
        key="transverse",
        title="transverse",
        p_low=0.348,
        p_high=0.368,
        max_inverse_kxy=0.50,
        paper_p=(
            0.365895,
            0.364699,
            0.363230,
            0.361597,
            0.359920,
            0.358081,
            0.356247,
            0.354366,
            0.352610,
            0.350893,
            0.349376,
        ),
        isotropically_mixed=False,
    ),
}


@dataclass(frozen=True)
class Ruler:
    label: str
    inverse_kxy: float
    paper_inverse_kxy: float
    kxy: float
    kz: float
    paper_p: float


def build_rulers(panel):
    """Return R0 and ten evenly spaced rulers from zero to the inset maximum."""
    rulers = [
        Ruler(
            label="R0",
            inverse_kxy=1.0 / ZERO_TEMPERATURE_KXY,
            paper_inverse_kxy=0.0,
            kxy=ZERO_TEMPERATURE_KXY,
            kz=ZERO_TEMPERATURE_KXY / 2.0,
            paper_p=panel.paper_p[0],
        )
    ]
    for index in range(1, 11):
        inverse_kxy = panel.max_inverse_kxy * index / 10.0
        rulers.append(
            Ruler(
                label="R{}".format(index),
                inverse_kxy=inverse_kxy,
                paper_inverse_kxy=inverse_kxy,
                kxy=1.0 / inverse_kxy,
                kz=0.5 / inverse_kxy,
                paper_p=panel.paper_p[index],
            )
        )
    return tuple(rulers)


def classify(panel, ruler, negative_probability, *, max_histograms, max_steps):
    pxy = initial_binary_histogram(ruler.kxy, negative_probability)
    pz_probability = negative_probability if panel.isotropically_mixed else 0.0
    pz = initial_binary_histogram(ruler.kz, pz_probability)

    growth_threshold = max(1e3, 1000.0 * ruler.kxy) if ruler.label == "R0" else 1e3
    phase, steps, _, _ = flow_to_sink(
        pxy,
        pz,
        max_steps=max_steps,
        growth_threshold=growth_threshold,
        zero_threshold=ZERO_THRESHOLD,
        min_fraction=MIN_SIGN_FRACTION,
        max_histograms=max_histograms,
    )
    if phase is None:
        raise RuntimeError(
            "{} {} remained unresolved after {} RG steps at p={:.8f}".format(
                panel.key, ruler.label, steps, negative_probability
            )
        )
    return phase, steps


def search_boundary(
    panel,
    ruler,
    *,
    max_histograms=MAX_HISTOGRAMS,
    bisection_steps=BISECTION_STEPS,
    max_steps=MAX_RG_STEPS,
):
    cache = {}

    def observe(probability):
        key = float(probability)
        if key not in cache:
            cache[key] = classify(
                panel,
                ruler,
                key,
                max_histograms=max_histograms,
                max_steps=max_steps,
            )
        return cache[key]

    low, high = panel.p_low, panel.p_high
    low_phase, _ = observe(low)
    high_phase, _ = observe(high)
    if low_phase != "ferromagnetic" or high_phase != "spin_glass":
        raise RuntimeError(
            "{} {} bracket did not straddle F/SG: p={} is {}, p={} is {}".format(
                panel.key, ruler.label, low, low_phase, high, high_phase
            )
        )

    for _ in range(bisection_steps):
        midpoint = 0.5 * (low + high)
        phase, _ = observe(midpoint)
        if phase == "ferromagnetic":
            low = midpoint
        elif phase == "spin_glass":
            high = midpoint
        else:
            raise RuntimeError(
                "{} {} encountered {} inside the F/SG bracket at p={:.8f}".format(
                    panel.key, ruler.label, phase, midpoint
                )
            )

    return {
        "panel": panel.key,
        "ruler": ruler.label,
        "inverse_kxy": ruler.inverse_kxy,
        "paper_inverse_kxy": ruler.paper_inverse_kxy,
        "kxy": ruler.kxy,
        "kz": ruler.kz,
        "p_paper": ruler.paper_p,
        "p_low": low,
        "p_high": high,
        "p_estimate": 0.5 * (low + high),
        "bracket_width": high - low,
        "classifications": len(cache),
        "max_flow_steps": max(steps for _, steps in cache.values()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--panel",
        choices=("all",) + tuple(PANELS),
        default="all",
        help="which Fig. 3 top panel to search",
    )
    parser.add_argument(
        "--ruler",
        choices=("all",) + tuple("R{}".format(index) for index in range(11)),
        default="all",
        help="which ruler to search",
    )
    parser.add_argument("--max-histograms", type=int, default=MAX_HISTOGRAMS)
    parser.add_argument("--bisection-steps", type=int, default=BISECTION_STEPS)
    parser.add_argument("--max-steps", type=int, default=MAX_RG_STEPS)
    args = parser.parse_args()
    if args.max_histograms < 1:
        parser.error("--max-histograms must be positive")
    if args.bisection_steps < 1:
        parser.error("--bisection-steps must be positive")
    if args.max_steps < 1:
        parser.error("--max-steps must be positive")

    panel_keys = tuple(PANELS) if args.panel == "all" else (args.panel,)
    rows = []
    for panel_key in panel_keys:
        panel = PANELS[panel_key]
        for ruler in build_rulers(panel):
            if args.ruler != "all" and ruler.label != args.ruler:
                continue
            print(
                "Searching {} {} (Kxy={:.6g}, Kz={:.6g})".format(
                    panel.key, ruler.label, ruler.kxy, ruler.kz
                ),
                flush=True,
            )
            row = search_boundary(
                panel,
                ruler,
                max_histograms=args.max_histograms,
                bisection_steps=args.bisection_steps,
                max_steps=args.max_steps,
            )
            rows.append(row)
            print(
                "  p_RG={:.8f}, p_paper={:.6f}, delta={:+.6f}, "
                "bracket={:.3g}, max-flow-steps={}".format(
                    row["p_estimate"],
                    row["p_paper"],
                    row["p_estimate"] - row["p_paper"],
                    row["bracket_width"],
                    row["max_flow_steps"],
                ),
                flush=True,
            )

    print(
        "\n{}-histogram deterministic RG; {} bisections; "
        "growth threshold 1e3 except R0 uses 1000*Kxy.".format(
            args.max_histograms, args.bisection_steps
        )
    )
    print(
        "Panel     Ruler   1/Kxy_sim 1/Kxy_paper Kxy        Kz         "
        "p_paper    p_RG       delta_p    bracket"
    )
    for row in rows:
        print(
            "{panel:10s} {ruler:4s} {inverse_kxy:10.6f} "
            "{paper_inverse_kxy:11.6f} {kxy:10.4f} {kz:10.4f} "
            "{p_paper:9.6f} {p_estimate:9.6f} "
            "{difference:+9.6f} {bracket_width:.3g}".format(
                difference=row["p_estimate"] - row["p_paper"], **row
            )
        )


if __name__ == "__main__":
    main()

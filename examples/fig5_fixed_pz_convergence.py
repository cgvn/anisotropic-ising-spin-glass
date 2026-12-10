"""Sweep the Fig. 5 top-left F/P boundary at fixed pz across sample counts.

The Pxy distribution stays on the plus Nishimori branch, with Kz/Kxy=2.
Reported differences are relative to the 1,000,000-sample estimate, not
statistical confidence intervals or errors against an exact critical point.
"""

import numpy as np

from ising_rg import (
    MAX_HISTOGRAMS,
    MAX_SAMPLES,
    flow_to_sink,
    initial_binary_distribution,
    nishimori_probability,
)


SAMPLE_COUNTS = (MAX_HISTOGRAMS, 250_000, 500_000, MAX_SAMPLES)
PZ_BAD = 0.1
KZ_BRACKET = (0.55, 0.70)
BISECTION_STEPS = 10
INITIAL_SEED = 20261209
FLOW_SEED = 20261210
GROWTH_THRESHOLD = 1e3
ZERO_THRESHOLD = 1e-8
MIN_SIGN_FRACTION = 1e-3
MAX_RG_STEPS = 80


def classify(kz, sample_size):
    kxy = kz / 2.0
    pxy_bad = nishimori_probability(kxy, branch="plus")
    initial_rng = np.random.default_rng(INITIAL_SEED)
    pxy = initial_binary_distribution(
        kxy, pxy_bad, sample_size=sample_size, rng=initial_rng
    )
    pz = initial_binary_distribution(
        kz, PZ_BAD, sample_size=sample_size, rng=initial_rng
    )
    phase, _, _, _ = flow_to_sink(
        pxy,
        pz,
        rng=np.random.default_rng(FLOW_SEED),
        sample_size=sample_size,
        max_steps=MAX_RG_STEPS,
        growth_threshold=GROWTH_THRESHOLD,
        zero_threshold=ZERO_THRESHOLD,
        min_fraction=MIN_SIGN_FRACTION,
    )
    return phase


def estimate_transition(sample_size):
    low, high = KZ_BRACKET
    low_phase = classify(low, sample_size)
    high_phase = classify(high, sample_size)
    if low_phase != "paramagnetic" or high_phase != "ferromagnetic":
        raise RuntimeError(
            "F/P bracket failed at N={}: low={}, high={}".format(
                sample_size, low_phase, high_phase
            )
        )

    for _ in range(BISECTION_STEPS):
        midpoint = 0.5 * (low + high)
        phase = classify(midpoint, sample_size)
        if phase == "paramagnetic":
            low = midpoint
        elif phase == "ferromagnetic":
            high = midpoint
        else:
            raise RuntimeError(
                "expected an F/P sink at N={}, Kz={:.9f}; got {}".format(
                    sample_size, midpoint, phase
                )
            )

    kz = 0.5 * (low + high)
    kxy = kz / 2.0
    pxy_line = nishimori_probability(kxy, branch="plus")
    pxy_count = int(np.floor(pxy_line * sample_size + 0.5))
    return {
        "sample_size": sample_size,
        "kz": kz,
        "inverse_kz": 1.0 / kz,
        "pxy_line": pxy_line,
        "pxy_sampled": pxy_count / float(sample_size),
        "bracket_width": high - low,
        "inverse_bracket_width": abs(1.0 / low - 1.0 / high),
    }


def main():
    results = [estimate_transition(count) for count in SAMPLE_COUNTS]
    reference = results[-1]["inverse_kz"]

    print(
        "Fig. 5 top-left F/P transition; pz={:.3f}; Kz/Kxy=2; "
        "Pxy plus Nishimori branch".format(PZ_BAD)
    )
    print(
        "Fixed seeds {} and {}; {} bisections; bracket {}; "
        "sink thresholds growth={} zero={} min_fraction={}".format(
            INITIAL_SEED,
            FLOW_SEED,
            BISECTION_STEPS,
            KZ_BRACKET,
            GROWTH_THRESHOLD,
            ZERO_THRESHOLD,
            MIN_SIGN_FRACTION,
        )
    )
    print(
        "N        Kz_est   1/Kz     pxy(line) pxy(samples) delta_pxy "
        "abs_delta_1/Kz_vs_1m bracket_width"
    )
    for result in results:
        result["delta_pxy"] = result["pxy_sampled"] - result["pxy_line"]
        result["abs_delta_inverse_kz"] = abs(result["inverse_kz"] - reference)
        print(
            "{sample_size:7d} {kz:.6f} {inverse_kz:.6f} {pxy_line:.8f} "
            "{pxy_sampled:.8f} {delta_pxy:+.3e} {abs_delta_inverse_kz:.3e} "
            "{inverse_bracket_width:.3e}".format(**result)
        )
    print(
        "The 1/Kz differences are convergence differences against the 1m "
        "estimate; the bracket width is search resolution. Neither is a "
        "statistical confidence interval or an error against an exact value."
    )


if __name__ == "__main__":
    main()

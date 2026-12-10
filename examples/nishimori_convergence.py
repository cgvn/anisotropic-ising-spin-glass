"""Compare the top-left Fig. 5 transition estimate across sample counts.

The point search is restricted to the plus-branch Pz Nishimori curve, as
expected for this multicritical point. Reported line residuals therefore
measure finite sample-count quantization only, not an independent test of the
Nishimori prediction.
"""

import numpy as np

from ising_rg import (
    MAX_HISTOGRAMS,
    flow_to_sink,
    initial_binary_distribution,
    nishimori_probability,
)


SAMPLE_COUNTS = (90_000, 150_000, 300_000)
KZ_BRACKET = (0.80, 0.82)
BISECTION_STEPS = 4
INITIAL_SEED = 20261209
FLOW_SEED = 20261210
GROWTH_THRESHOLD = 1e3
ZERO_THRESHOLD = 1e-8
MIN_SIGN_FRACTION = 1e-3
MAX_RG_STEPS = 80


def classify_on_line(kz, sample_size):
    kxy = kz / 2.0
    pxy_bad = nishimori_probability(kxy, branch="plus")
    pz_bad = nishimori_probability(kz, branch="plus")
    initial_rng = np.random.default_rng(INITIAL_SEED)
    pxy = initial_binary_distribution(
        kxy, pxy_bad, sample_size=sample_size, rng=initial_rng
    )
    pz = initial_binary_distribution(
        kz, pz_bad, sample_size=sample_size, rng=initial_rng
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
    low_phase = classify_on_line(low, sample_size)
    high_phase = classify_on_line(high, sample_size)
    if low_phase != "paramagnetic" or high_phase in (None, "paramagnetic"):
        raise RuntimeError(
            "Kz bracket failed at N={}: low={}, high={}".format(
                sample_size, low_phase, high_phase
            )
        )

    for _ in range(BISECTION_STEPS):
        midpoint = 0.5 * (low + high)
        phase = classify_on_line(midpoint, sample_size)
        if phase == "paramagnetic":
            low = midpoint
        elif phase is not None:
            high = midpoint
            high_phase = phase
        else:
            break

    kz = 0.5 * (low + high)
    pz_line = nishimori_probability(kz, branch="plus")
    negative_count = int(np.floor(pz_line * sample_size + 0.5))
    pz_sampled = negative_count / float(sample_size)
    probability_error = pz_sampled - pz_line
    log_odds_error = np.log1p(-pz_sampled) - np.log(pz_sampled) - 2.0 * kz
    return {
        "sample_size": sample_size,
        "kz": kz,
        "inverse_kz": 1.0 / kz,
        "pz_line": pz_line,
        "pz_sampled": pz_sampled,
        "probability_error": probability_error,
        "log_odds_error": log_odds_error,
        "bracket_width": high - low,
        "upper_phase": high_phase,
    }


def main():
    if SAMPLE_COUNTS[0] != MAX_HISTOGRAMS:
        raise RuntimeError("the first requested count should match the paper's 90k cap")

    print("Top-left Fig. 5; Kz/Kxy=2; Pxy and Pz use the plus Nishimori branch")
    print(
        "Fixed seeds {} and {}; {} bisections; sink thresholds growth={} zero={} min_fraction={}".format(
            INITIAL_SEED,
            FLOW_SEED,
            BISECTION_STEPS,
            GROWTH_THRESHOLD,
            ZERO_THRESHOLD,
            MIN_SIGN_FRACTION,
        )
    )
    print(
        "N       Kz_est   1/Kz     pz(line)  pz(samples)  delta_p       delta_log_odds"
    )
    for sample_size in SAMPLE_COUNTS:
        result = estimate_transition(sample_size)
        print(
            "{sample_size:7d} {kz:.6f} {inverse_kz:.6f} {pz_line:.8f} "
            "{pz_sampled:.8f} {probability_error:+.3e} {log_odds_error:+.3e}".format(
                **result
            )
        )
        print(
            "        bracket_width={:.2e}, upper_sink={}".format(
                result["bracket_width"], result["upper_phase"]
            )
        )
    print(
        "delta_p and delta_log_odds are nearest-count quantization errors. "
        "They are not statistical confidence intervals or independent evidence "
        "that the RG triple point lies on the Nishimori curve."
    )


if __name__ == "__main__":
    main()

"""Estimate a top-left Fig. 5 phase-boundary point on the Nishimori line.

The panel has Kz/Kxy = 2 and fixes Pxy to its plus-branch Nishimori line.
The reported point is the first loss of the paramagnetic sink along the Pz
Nishimori line, located by bisection in Kz.
"""

import numpy as np

from ising_rg import (
    MAX_HISTOGRAMS,
    flow_to_sink,
    initial_binary_distribution,
    nishimori_probability,
)


SAMPLE_SIZE = MAX_HISTOGRAMS
INITIAL_SEED = 20261209
FLOW_SEED = 20261210
GROWTH_THRESHOLD = 1e3
ZERO_THRESHOLD = 1e-8
MIN_SIGN_FRACTION = 1e-3
MAX_RG_STEPS = 80


def classify_on_nishimori_line(kz):
    kxy = kz / 2.0
    pxy_bad = nishimori_probability(kxy, branch="plus")
    pz_bad = nishimori_probability(kz, branch="plus")

    initial_rng = np.random.default_rng(INITIAL_SEED)
    pxy = initial_binary_distribution(
        kxy, pxy_bad, sample_size=SAMPLE_SIZE, rng=initial_rng
    )
    pz = initial_binary_distribution(
        kz, pz_bad, sample_size=SAMPLE_SIZE, rng=initial_rng
    )
    phase, steps, _, _ = flow_to_sink(
        pxy,
        pz,
        rng=np.random.default_rng(FLOW_SEED),
        sample_size=SAMPLE_SIZE,
        max_steps=MAX_RG_STEPS,
        growth_threshold=GROWTH_THRESHOLD,
        zero_threshold=ZERO_THRESHOLD,
        min_fraction=MIN_SIGN_FRACTION,
    )
    return phase, steps


def main():
    low, high = 0.80, 0.82
    low_phase, _ = classify_on_nishimori_line(low)
    high_phase, _ = classify_on_nishimori_line(high)
    if low_phase != "paramagnetic":
        raise RuntimeError("lower Kz bracket endpoint is not paramagnetic")
    if high_phase is None or high_phase == "paramagnetic":
        raise RuntimeError("upper Kz bracket endpoint is not in an ordered sink")

    for _ in range(7):
        midpoint = 0.5 * (low + high)
        phase, _ = classify_on_nishimori_line(midpoint)
        if phase == "paramagnetic":
            low = midpoint
        elif phase is not None:
            high = midpoint
            high_phase = phase
        else:
            break

    kz = 0.5 * (low + high)
    kxy = kz / 2.0
    pz_bad = nishimori_probability(kz, branch="plus")
    pxy_bad = nishimori_probability(kxy, branch="plus")
    print("Top-left Fig. 5: Kz/Kxy = 2, both Nishimori plus branches")
    print("sample_size={}, seeds=({}, {})".format(
        SAMPLE_SIZE, INITIAL_SEED, FLOW_SEED
    ))
    print(
        "RG sink bracket: paramagnetic Kz={:.9f}, {} Kz={:.9f}".format(
            low, high_phase, high
        )
    )
    print("estimated coordinates: pz={:.8f}, 1/Kz={:.8f}".format(pz_bad, 1.0 / kz))
    print("fixed-direction inputs: Kxy={:.8f}, pxy={:.8f}".format(kxy, pxy_bad))
    print(
        "Numerical bracket only; sampling and finite-sink thresholds add "
        "unquantified uncertainty."
    )


if __name__ == "__main__":
    main()

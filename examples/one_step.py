"""Run one sampled Pxy RG step for chosen coupling and disorder distributions."""

import numpy as np

from ising_rg import initial_binary_distribution, pxy_transform


def main():
    rng = np.random.default_rng(20261209)
    size = 10_000
    pxy = initial_binary_distribution(0.7, 0.22, sample_size=size, rng=rng)
    pz = initial_binary_distribution(0.45, 0.12, sample_size=size, rng=rng)
    updated = pxy_transform(pxy, pz, sample_size=size, rng=rng)
    print("Pxy': {} samples".format(updated.size))
    print("mean={:.6g}, std={:.6g}".format(updated.mean(), updated.std()))
    print("fraction negative={:.6g}".format(np.mean(updated < 0.0)))


if __name__ == "__main__":
    main()

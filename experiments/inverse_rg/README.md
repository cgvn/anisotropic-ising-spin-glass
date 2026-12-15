# Inverse-RG information-loss experiment

This experiment follows the two-stage design: first measure many-to-one
behavior and local sensitivity of a labeled one-step block; then compare raw
empirical marginal samples, mean-\(|K|\)-normalized samples, and signed
histograms through a seeded RG trajectory.

The implementation freezes the repository's current \(P'_{xy}\) and
\(P'_z\) operation graphs and treats their topology as verified for this
experiment, as specified by the investigator. It checks the expected 27
input couplings: 15 \(xy\) and 12 \(z\) for the \(P'_{xy}\) output, and 16
\(xy\) and 11 \(z\) for \(P'_z\). The distribution-level graphs make 12
\(P'_{xy}\) and 9 \(P'_z\) binary convolution calls. Every repeated
distribution operand in the block expression is expanded into a distinct
labeled bond input.

## What it measures

### Exact labeled block maps

For each direction, the 27 input couplings are mapped deterministically to
one effective coupling using the package's bond-move and decimation
equations. The report includes:

- A central finite-difference \(1 \times 27\) Jacobian, singular values,
  numerical rank, nullity, and a finite perturbation along a null direction.
- An exact move-pair collision obtained by increasing one sibling coupling
  and decreasing the other by the same amount, plus its input and output
  differences.
- The complete 27 input values and all 26 intermediate effective couplings
  for each exact block.
- Bounded multistart damped Gauss-Newton inversions. These seek any input
  whose scalar block output matches the target; they do not prove global
  optimality or cryptographic hardness.

Because a scalar block output is a map from 27 real inputs to one real
output, a generic smooth point has at least 26 locally unobservable
directions. This structural fact is reported rather than presented as a
surprising discovery.

### Finite-sample RG trajectories

For each case and realization, the script stores raw \(P_{xy}\) and \(P_z\)
sample arrays at every requested step, normalized arrays, the separate
mean-\(|K|\) scale factors, and the explicit left/right permutation indices
used by every move/decimation call. The same saved pairings are replayed for
central finite-difference perturbations, preventing a change in Monte Carlo
pairings from being mistaken for sensitivity to the input.

At depths 5, 10, 20, 29, and 30, the report gives raw and normalized
directional derivative RMS values. Histogram CSV files contain
mean-\(|K|\)-normalized signed-bin representatives, weights, and
quantization RMS error at 32, 64, and 128 bin budgets. Scale is stored
separately so the normalized samples plus scale retain the unnormalized
sample values. The report also compares baseline and perturbed normalized
histograms using total variation on fixed symmetric grids at those bin
counts. Per-step numeric diagnostics record zero and subnormal sample counts
so floating-point underflow is not mistaken for exact physical zero or an
intrinsic collision. Initial-state checks explicitly demonstrate the scale
ambiguity of normalization and the order/ancestry loss of a marginal
histogram; the latter does not imply loss of information in the mathematical
distribution itself.

Default cases are the two prior R5 SG-side points, a low-disorder control, a
weak-coupling/high-disorder control, and an all-positive-bond control.
Each realization has independent disorder and pairing seeds. These controls
are parameter labels only; this experiment does not reclassify their phases.

## Run

From the repository root:

```powershell
python experiments\inverse_rg\experiment.py
```

Default settings use 128 samples per direction, two realizations per case,
and 30 RG steps. For a quick smoke run:

```powershell
python experiments\inverse_rg\experiment.py --sample-size 16 --realizations 1 --steps 5 --output $env:TEMP\inverse-rg-smoke
```

Each run writes `report.json`, one compressed `.npz` trajectory per case and
realization, and a corresponding histogram `.csv`. The report records seed,
sample count, depths, bin budgets, inverse settings, and operation counts.
The `.npz` files preserve the initial arrays and every permutation index;
`replay_saved_trajectory(path)` in `experiment.py` reproduces and checks the
stored raw trajectory exactly with those pairings.

## Interpretation limits

The exact block map tests information loss at the 27-bond hierarchical-block
level. The iterative path is the existing finite-sample RG of *marginal bond
distributions*, not a spatial microscopic spin configuration with bond
identities and geometry. Its samples are paired by recorded permutations;
they do not represent the \(27^n\) distinct microscopic leaves of a depth-\(n\)
spatial lattice.

The histogram error measures representation quantization for the samples
given. No channel-noise model, mutual information, entropy, or security
estimate is asserted. The inverse routine is a baseline for finding an
alternative valid preimage of one scalar block output, not a reconstruction
of a full microscopic realization. Sampling depth, histogram resolution,
finite-difference step, and solver tolerances should be varied before drawing
physical conclusions. Decimation uses a small-coupling stable identity to
avoid falsely rounding weak interactions to zero through subtraction of
nearly equal log-cosh values; this numerical correction is included because
deep paramagnetic flows can enter that regime.

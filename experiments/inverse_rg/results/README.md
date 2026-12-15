# Inverse-RG experiment: pilot results

## Executive summary

The pilot confirms that each exact hierarchical block compresses 27 labeled
couplings to one effective coupling. Its numerical Jacobian has rank 1 and
nullity 26 in every tested block, as expected from the map's dimensions.
Constructed perturbations of two bonds entering the same parallel move leave
the output unchanged. A multistart solver also found inputs matching each
target block output, but it was solving for one scalar—not reconstructing an
original 27-bond realization.

The distribution-flow results are more limited. With only 128 empirical
samples per direction, small input perturbations can yield large
seed-dependent changes in late normalized distributions, especially for the
transverse R5 case. This is a finite-sample sensitivity observation, not an
estimate of physical information loss or computational hardness. The
weak-coupling control also reaches floating-point zero, so its late zero
states cannot be treated as exact physical zeros.

**No entropy, mutual information, or cryptographic-security estimate was
made.** This pilot does not establish a trapdoor construction.

## Run settings

| Setting | Value |
|---|---:|
| Cases | 5 |
| Independent realizations per case | 2 |
| Empirical samples per direction | 128 |
| RG steps | 30 |
| Reported depths | 5, 10, 20, 29, 30 |
| Signed histogram budgets | 32, 64, 128 |
| Base seed | 20261214 |
| Jacobian | Central differences, relative step \(10^{-6}\) |
| RG finite-difference perturbation | \(10^{-5}\) times the initial scale |
| Noise model | None |

Cases were the previously analyzed mixed and transverse R5 SG-side points,
plus low-disorder, weak-coupling/high-disorder, and all-positive-bond
controls. Per-case parameters and realization seeds are in
`../output/report.json`.
Every RG convolution's left and right pairing indices are saved, so the
finite-sample trajectory and its fixed-pairing perturbations can be replayed.

## Exact 27-bond block results

There are 20 block evaluations: two topologies for each of five cases and
two realizations.

| Measurement | Pilot result |
|---|---:|
| Inputs per block | 27 |
| Intermediate effective couplings retained per block | 26 |
| Numerical Jacobian rank | 1 in all 20 blocks |
| Numerical nullity | 26 in all 20 blocks |
| Move-pair collision output error | 0 in all 20 blocks |
| Multistart fits matching the scalar output | 80 of 80 |

The collision changes two labeled sibling inputs by \(+\delta\) and
\(-\delta\) within the same parallel bond move, preserving their sum exactly.
This explicitly demonstrates a many-to-one direction in the block map; it is
a consequence of the transformation, not a surprising discovery. The
multistart fits match the scalar block output within the configured tolerance,
but their recovered inputs generally differ from the original. This tests
existence of alternative preimages, not an attack on a full RG trajectory.

Two further representation collisions are demonstrated at initialization:

- Multiplying all couplings by two changes the raw state but leaves the
  state normalized by its mean absolute coupling unchanged (maximum
  normalized difference 0 in these checks).
- Permuting sample order changes the stored sample array but leaves its
  weighted marginal histogram unchanged. This loses sample-index ancestry,
  not information intrinsic to an unordered probability distribution.

## Finite-sample sensitivity

The table gives the range of total-variation distances between baseline and
perturbed normalized histograms. Ranges combine both R5 realizations,
directions, perturbation signs, and the 32-, 64-, and 128-bin fixed grids.

| RG depth | Mixed R5 TV range | Transverse R5 TV range |
|---:|---:|---:|
| 5 | 0–0 | 0–0 |
| 10 | 0–0.0391 | 0–0.0625 |
| 20 | 0–0.4297 | 0.1953–0.5000 |
| 29 | 0–0.4766 | 0.1641–0.4609 |
| 30 | 0–0.4688 | 0.1875–0.5156 |

This indicates that these particular fixed-pairing sample trajectories can
be sensitive to a small input perturbation at later depths. The mixed-case
range includes zero because one realization/perturbation combination remains
indistinguishable on some fixed histogram grids. The variation across seeds
and bins prevents interpreting this as a stable exponent, universal
instability, or loss of the underlying physical realization.

The raw directional-derivative RMS also grows dramatically along several
strong-coupling flows, while scale-normalized derivatives vary widely by
case and realization. For example, the two mixed R5 realizations have
step-30 normalized derivative RMS values of approximately
\(6.6\times10^{-12}\) and \(3.3\times10^4\). This spread is a warning that
the result is dominated by finite-sample trajectory and scaling behavior at
this pilot size; it is not evidence of attacker difficulty.

## Histogram resolution

At step 30, the mean normalized RMS quantization errors across the two
realizations are:

| Case | 32 bins, Pxy / Pz | 64 bins, Pxy / Pz | 128 bins, Pxy / Pz |
|---|---:|---:|---:|
| Mixed R5 | 0.0285 / 0.0275 | 0.0110 / 0.0115 | 0 / 0 |
| Transverse R5 | 0.0448 / 0.0442 | 0.0197 / 0.0183 | 0 / 0 |

Zero error at 128 bins is expected here: there are at most 128 empirical
samples, so this budget does not need to merge distinct values. The lower
budgets show measurable quantization. These values depend on this pilot's
samples and are not estimates of asymptotic information retention.

## Numerical caveat: weak-coupling underflow

In the weak-coupling/high-disorder control, mean \(|K|\) falls to roughly
\(10^{-180}\) by depth 5. All 128 samples in each direction are exactly
floating-point zero by depth 10 and remain zero thereafter. A small-coupling
stable decimation formula was added to avoid cancellation when subtracting
nearly equal log-cosh values, but it cannot prevent eventual floating-point
underflow as the physical couplings continue to shrink. The zero counts in
`../output/report.json` must therefore be read as a numerical range limit, not a
demonstrated exact zero-coupling fixed point.

## Reproducibility and interpretation

Run the pilot from the repository root:

```powershell
python experiments\inverse_rg\experiment.py
```

Generated arrays, histograms, and the detailed machine-readable report are
written to the ignored `../output/` directory. Each
`.npz` stores initial arrays, raw and normalized trajectories, scale factors,
and explicit pairings; the report also records all block inputs,
intermediates, tolerances, and solver results.

The exact block study uses a labeled hierarchical block. The iterative RG
study, by contrast, evolves finite empirical **marginal distributions**; it
does not track a spatial microscopic lattice with bond identities and
geometry, and its depth-30 sample arrays are not the \(27^{30}\) microscopic
leaves of a literal lattice. Results should be revisited with larger sample
counts, more disorder realizations, and multiple sample sizes. A specified
measurement-noise model and a full microscopic state map would be necessary
before interpreting these measurements as information-theoretic quantities.

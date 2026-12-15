# Anisotropic Ising spin-glass RG

This repository implements the bond transformations and the recoverable
quenched-distribution renormalization-group calculation described in
[K. Singh and A. P. Young, *Reentrant and Forward Phase Diagrams of the
Anisotropic Three-Dimensional Ising Spin Glass* (arXiv:0802.0771v2)](https://arxiv.org/abs/0802.0771).

## Implemented

- Parallel bond moving: `K_eff = K1 + K2`.
- Two-bond series decimation:
  `K_eff = 0.5 log(cosh(K1 + K2) / cosh(K1 - K2))`, evaluated stably.
- Binary initial disorder:
  `P_u(K) = (1-p_u) delta(K-K_u) + p_u delta(K+K_u)`.
- The paper's stated 12-operation, 27-input transformation for `Pxy'`.
- The current interpretation of the 27-input `Pz'` graph in Figure 2.
- Weighted signed-histogram distributions and capped deterministic convolutions.
- Both signs of the Nishimori relation, `(1-p)/p = exp(±2K)`, and its inverse.
- Phase-sink classification from the paper's signed-interaction mean table.

The lower graph in Figure 2 is currently interpreted as four parallel
branches, each with three series stages of two parallel bonds (`Pxy`, `Pz`,
`Pxy`), plus one three-`Pz` series branch; these five branches are combined
in parallel. The paper says only that `Pz'` uses 27 inputs in a different
sequence dictated by this graph; it does not print an operation list.
Therefore this `Pz'` sequencing is an unverified interpretation, not a
confirmed transcription. It uses 27 inputs and passes an isotropic-limit
test, but neither check uniquely verifies the anisotropic topology.

The sink classifier uses numerical growth/zero thresholds and a minimum
retained sign weight, because a finite empirical sample cannot literally
reach the table's zero and infinite limits. These thresholds are numerical
controls rather than values reported in the paper. Results near phase
boundaries can depend on sample size, random seed, iteration limit, and these
thresholds.

## Distribution representations

The package supports both equal-weight empirical samples and weighted signed
histograms. The sample-based API remains available through
`initial_binary_distribution`, `pxy_transform`, and `pz_transform`; it uses
permutation or replacement sampling during convolutions.

For weighted histograms, use `initial_binary_histogram` and the
`pxy_histogram_transform` / `pz_histogram_transform` functions, or pass those
histograms to `flow_to_sink`. Histogram convolutions enumerate all pairs when
their product fits under the cap. Before a larger convolution, inputs are
compressed using separate equal-width ranges for positive and negative
interactions. Each bin stores the probability-weighted mean interaction and
the sum of its probabilities; exact zeros remain separate. The outermost interactions on
each sign whose combined probability is at most `tail_probability` are
aggregated into one weighted-mean tail bin per sign (default `1e-12`). The
default output cap is 90,000 histograms. When both signs occur, the bin budget
is divided as evenly as possible between them.

The 2008 paper specifies separate positive/negative binning,
probability-weighted combination, and a 90,000-histogram cap. Its cited parent
paper, [Hinczewski and Berker (2005)](https://arxiv.org/abs/cond-mat/0507293),
adds that the grid merge preserves each cell's mean and standard deviation,
shares points near cell boundaries proportionately between adjacent cells,
and combines negligible out-of-grid tails. This implementation currently
uses weighted-mean representatives: it does not preserve the within-bin
standard deviation or proportionately share points near grid-cell boundaries.
Its explicit `tail_probability` policy approximates the paper's out-of-grid
tail aggregation, but the paper does not state a cutoff. The equal-width grid
and balanced sign-bin budget are also implementation choices where the papers
do not give enough numerical detail for exact reproduction. This deterministic
implementation is therefore a signed-bin approximation, not the paper's full
algorithm.

For empirical samples, binary initialization uses the nearest representable
negative-bond count. A convolution independently permutes each full input
sample when it has `sample_size` entries; other input sizes are sampled with
replacement. Pass an explicit `numpy.random.Generator` to each stochastic
operation. For example, `numpy.random.default_rng(2026)` makes runs
reproducible with the same NumPy version and the same sequence of calls.
Changing sample size or call order changes subsequent random draws.

## Inverse-RG experiment

The reproducible information-loss and inverse-RG experiment is documented in
[`experiments/inverse_rg/README.md`](experiments/inverse_rg/README.md). It
compares labeled 27-bond block maps with raw, normalized, and histogram
representations along fixed-pairing empirical trajectories. Run it from the
repository root with:

```powershell
python experiments\inverse_rg\experiment.py
```

The pilot summary and its interpretation are in
[`experiments/inverse_rg/results/README.md`](experiments/inverse_rg/results/README.md).

## Run

Requires Python 3.9+ and NumPy:

```powershell
python -m pip install -e .
python -m unittest discover -s tests -v
python examples\one_step.py
python examples\reproduce_fig5_point.py
python examples\nishimori_convergence.py
python examples\fig5_fixed_pz_convergence.py
python examples\recreate_fig5_top_left.py --output artifacts\fig5_top_left_recreated.png
python examples\recreate_fig5_middle_left.py --output artifacts\fig5_middle_left_isotropic.png
python examples\recreate_fig3_top_insets.py
python examples\fig3_r5_distribution_progression.py
python examples\fig3_r5_sg_fixed_distribution.py
```

The example performs one `Pxy` update for supplied `Pxy` and `Pz` samples.
For the weighted-histogram path, initialize with
`initial_binary_histogram(K, p)` and pass the resulting distributions to
`flow_to_sink(..., max_histograms=90_000)`; no RNG or sample count is needed.
`reproduce_fig5_point.py` finds a sink-change estimate along the top-left
panel's Nishimori line using the full two-direction RG. It uses the 90,000
sample cap, fixed seeds, and configurable-in-code sink thresholds; the
printed bisection bracket does not include Monte Carlo or threshold error.
`fig5_fixed_pz_convergence.py` instead holds \(p_z=0.1\), varies \(K_z\) with
\(K_{xy}=K_z/2\), and keeps \(P_{xy}\) on its plus Nishimori branch. It reports
count-sweep differences against the 1,000,000-sample estimate, not statistical
confidence intervals or exact critical-point errors.
The phase-map script needs the optional `plot` extra (`pip install -e ".[plot]"`)
and renders a coarse empirical-RG grid, not the paper's original binned data.

`recreate_fig3_top_insets.py` searches the F/SG boundary across R0 and R1-R10
for the isotropically mixed and transverse Fig. 3 top insets. It uses the
paper's 90,000-histogram cap by default, deterministic weighted histograms,
and eight p-bisection steps over each inset's full displayed concentration
range. Paper p references are digitized from the plotted curves. R0 uses
finite `Kxy=100000`, `Kz=50000` as a zero-temperature approximation; its
growth threshold is scaled to avoid classifying the large bare coupling as a
sink. The `Pz'` topology and histogram binning remain approximate, so these
searches are numerical comparisons rather than exact reproduction.
`fig3_r5_distribution_progression.py` follows the weighted distributions
step-by-step at the final R5 F-side and SG-side bisection brackets in both
top panels. It plots signed-log probability-mass heatmaps for `Pxy` and `Pz`.
`fig3_r5_sg_fixed_distribution.py` continues both R5 SG-side cases for 30
steps. It reports KL divergence both before and after normalizing each
distribution by its mean absolute coupling; the latter isolates shape changes
from the SG strong-coupling runaway. It also reports Jensen-Shannon and
one-dimensional Wasserstein distances on common signed-log bins, and creates
separate step-29/30 overlays of \(|K|/\langle|K|\rangle\) for each R5 SG case,
with adjacent-step KL, JS, and Wasserstein metrics for the normalized
magnitude distributions. It also creates signed linear-axis plots of
\(K/\langle|K|\rangle\) with moment-matched Gaussian fits; the log-axis plots
use a coarser 300-bin signed axis. The log-axis plots are retained. The saved
R5 progression and 30-step stability results are documented in
`results/fig3_r5_sg_distribution_stability.md`.
The discussion of the small-\(|K|\) tail variability and all associated R5
plots is captured in `results/discussion.md`.

# Discussion: Fig. 3 R5 distributions

This note records the full R5 discussion: the two Fig. 3 top-inset boundary
cases, their F/SG distribution flows, the 30-step SG stability comparison,
the step-29/30 absolute-coupling overlays, mean-|K| normalization, and the
Gaussian-fit check.

## Cases and boundary flows

The boundary search used eight p-bisection steps, deterministic weighted
histograms, and a 90,000-histogram cap. The paper's plotted reference curves
were digitized; the endpoints below are numerical brackets, not exact
tabulated transition coordinates.

| Fig. 3 top inset | \(K_{xy}\) | \(K_z\) | F-side endpoint | SG-side endpoint | F / SG sink step |
|---|---:|---:|---|---|---:|
| Isotropically mixed | 2.857142857 | 1.428571429 | \(p_{xy}=p_z=0.236171875\) | \(p_{xy}=p_z=0.2362109375\) | 15 / 15 |
| Transverse | 4 | 2 | \(p_{xy}=0.358390625,\ p_z=0\) | \(p_{xy}=0.35846875,\ p_z=0\) | 14 / 13 |

The bracket widths are \(3.91\times10^{-5}\) for the mixed case and
\(7.81\times10^{-5}\) for the transverse case. The four flows were visualized
as weighted probability-mass distributions for \(P_{xy}\) and \(P_z\):

![R5 distribution progression at the final F/SG brackets](fig3_r5_distribution_progression.png)

## SG flow through 30 steps

The SG-side endpoint of each R5 case was iterated through 30 RG steps. Both
flows remained classified as spin glass at step 30. The interaction scale
continued to grow:

| Case | Step 29 mean \(|K|\) | Step 30 mean \(|K|\), \(P_{xy}\) | Step 30 mean \(|K|\), \(P_z\) |
|---|---:|---:|---:|
| Mixed | \(\approx 50{,}340\) | 65,734.7 | 65,736.2 |
| Transverse | \(\approx 74{,}050\) | 96,699.3 | 96,698.5 |

The late-step divergence metrics compare step \(n\) to \(n-1\). KL is
\(D_{\mathrm{KL}}(P_n\Vert P_{n-1})\); the shape versions first normalize
each directional distribution by its own mean absolute coupling.

| Case | Step-30 shape KL \(P_{xy}/P_z\) (nats) | Step-30 shape JS \(P_{xy}/P_z\) (nats) | Step-30 shape \(W_1\) \(P_{xy}/P_z\) |
|---|---:|---:|---:|
| Mixed | \(1.244\times10^{-5}/8.574\times10^{-5}\) | \(3.111\times10^{-6}/2.143\times10^{-5}\) | \(2.924\times10^{-4}/5.523\times10^{-4}\) |
| Transverse | \(2.458\times10^{-5}/3.483\times10^{-5}\) | \(6.145\times10^{-6}/8.702\times10^{-6}\) | \(3.543\times10^{-4}/3.264\times10^{-4}\) |

Over steps 16–30, median shape KL values were \(2.606\times10^{-5}\) and
\(3.584\times10^{-5}\) for mixed \(P_{xy}\) and \(P_z\), and
\(2.563\times10^{-5}\) and \(4.229\times10^{-5}\) for transverse \(P_{xy}\)
and \(P_z\). Median per-direction JS was at most \(1.057\times10^{-5}\);
median Wasserstein distance was at most \(5.523\times10^{-4}\) in signed-log
coordinates. These results indicate small adjacent-step changes in the
normalized shapes at this resolution, not an exact fixed distribution. Raw
KL remains about 0.1–0.2 nats late in the flow because the overall coupling
scale is still running away.

![Normalized distribution shapes through RG step 30](fig3_r5_sg_normalized_distributions.png)

![KL, JS, and Wasserstein diagnostics through RG step 30](fig3_r5_sg_metrics.png)

## Step-29/30 \(|K|\) overlays and main observation

Each figure overlays steps 29 and 30 separately for the mixed and transverse
cases, with one panel each for \(P_{xy}\) and \(P_z\). The horizontal
coordinate is \(\log_{10}(1+|K|)\), and the vertical coordinate is probability
mass per equal-width log bin; the probability axis is logarithmic.

![Mixed R5 SG absolute-coupling distributions at steps 29 and 30](fig3_r5_mixed_sg_absK_overlay.png)

![Transverse R5 SG absolute-coupling distributions at steps 29 and 30](fig3_r5_transverse_sg_absK_overlay.png)

In raw coordinates the dominant, large-\(|K|\) peaks overlap closely between
steps 29 and 30 while the distributions shift right as mean \(|K|\) grows.
The small-\(|K|\) tail looked substantially more variable in this raw view.
Since the positive side is expected to grow during SG flow, we repeated the
comparison after normalizing each directional distribution at each step by
its own \(\langle|K|\rangle\). The step-29 and step-30 normalized-magnitude
curves nearly coincide across the plotted range, including the low-magnitude
tail. Thus most of the apparent raw-coordinate change is consistent with
overall scale growth rather than large changes in normalized shape.

![Mixed R5 SG normalized magnitudes at steps 29 and 30](fig3_r5_mixed_sg_normalized_absK_overlay.png)

![Transverse R5 SG normalized magnitudes at steps 29 and 30](fig3_r5_transverse_sg_normalized_absK_overlay.png)

The normalized-magnitude KL, JS, and Wasserstein distances compare step \(n\)
against step \(n-1\). At step 30:

| Case | KL \(P_{xy}/P_z\) (nats) | JS \(P_{xy}/P_z\) (nats) | \(W_1\) \(P_{xy}/P_z\) |
|---|---:|---:|---:|
| Mixed | \(2.714\times10^{-5}/2.202\times10^{-4}\) | \(6.783\times10^{-6}/5.483\times10^{-5}\) | \(2.263\times10^{-4}/4.597\times10^{-4}\) |
| Transverse | \(8.017\times10^{-5}/5.437\times10^{-5}\) | \(2.001\times10^{-5}/1.360\times10^{-5}\) | \(2.805\times10^{-4}/2.212\times10^{-4}\) |

Over steps 16–30, the largest median normalized-magnitude JS was
\(5.483\times10^{-5}\), and the largest median \(W_1\) was
\(4.597\times10^{-4}\) in normalized log-magnitude coordinates. The remaining
changes are small at this histogram resolution but nonzero, so this supports
near-invariance rather than an exact fixed point. The earlier low-\(|K|\)
variability remains a qualitative feature of the unnormalized plot; the
normalized comparison does not show comparable step-to-step movement.

![Normalized-magnitude KL, JS, and Wasserstein distances through 30 steps](fig3_r5_sg_normalized_absK_metrics.png)

The raw-tail differences are not Monte Carlo sampling noise: the runs use
deterministic weighted histograms. Histogram compression and finite bin
resolution may affect low-probability bins, and this analysis does not
separate those numerical effects from true tail evolution.

## Are the normalized fixed distributions Gaussian?

To keep both signs visible, the signed distributions were plotted on a linear
axis \(K/\langle|K|\rangle\), with step-29 and step-30 curves and a
moment-matched Gaussian for each \(P_{xy}\) and \(P_z\) distribution. The
existing log-axis plots were kept. After the first signed plots looked noisy
at 500 bins, they were coarsened to 300 equal-width bins over the central
99.9% of the absolute normalized coupling. Step 29/30 data are blue/orange;
their Gaussian fits use dashed green/dash-dot purple. The fit and JS
comparison include overflow bins for the tails.

![Mixed R5 signed normalized distributions with Gaussian fits](fig3_r5_mixed_sg_signed_normalized_gaussian.png)

![Transverse R5 signed normalized distributions with Gaussian fits](fig3_r5_transverse_sg_signed_normalized_gaussian.png)

Across both R5 cases, both directions, and steps 29–30, fitted means are
within \(2.4\times10^{-7}\) of zero; standard deviations range from 1.26236
to 1.26241. Skewness is negligible, excess kurtosis is approximately 0.1611,
and binned JS divergence from the fitted Gaussian is 0.00258–0.00338 nats.
The SG fixed shapes are therefore approximately Gaussian at this resolution,
with modestly heavier tails than a Gaussian, not exactly Gaussian. For a
zero-mean Gaussian normalized to unit mean absolute value, the expected
standard deviation is \(\sqrt{\pi/2}\approx1.2533\), close to but below the
observed value.

No sampling-based normality p-value is reported: the weighted histogram
calculation is deterministic. The fit summary is saved in
`fig3_r5_sg_gaussian_fit.csv`.

## Reproducibility and limitations

Run the stability and overlay calculation with:

```powershell
python examples\fig3_r5_sg_fixed_distribution.py --metric-csv results\fig3_r5_sg_stability.csv --distribution-plot results\fig3_r5_sg_normalized_distributions.png --metric-plot results\fig3_r5_sg_metrics.png --magnitude-plot-dir results --normalized-magnitude-metric-plot results\fig3_r5_sg_normalized_absK_metrics.png --signed-linear-plot-dir results --gaussian-fit-csv results\fig3_r5_sg_gaussian_fit.csv
```

KL and JS use smoothed common signed-log histograms spanning \([-30,30]\)
with 600 bins and a \(10^{-12}\) pseudocount. Wasserstein distance uses the
same grid. The RG distributions use deterministic weighted histograms with a
90,000-histogram cap. The \(P'_z\) topology is still an unverified
interpretation; therefore these results do not establish exact reproduction
of the paper's phase boundaries or fixed distributions.

Detailed per-step results are in `fig3_r5_sg_stability.csv` and
`fig3_r5_sg_stability_step_summaries.csv`. The earlier detailed stability
report is `fig3_r5_sg_distribution_stability.md`.

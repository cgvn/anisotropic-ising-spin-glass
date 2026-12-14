# Discussion: Fig. 3 R5 distributions

This note records the full R5 discussion: the two Fig. 3 top-inset boundary
cases, their F/SG distribution flows, the 30-step SG stability comparison,
and the step-29/30 absolute-coupling overlays.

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

The dominant, large-\(|K|\) peaks overlap closely between steps 29 and 30,
while the distributions shift right as the mean \(|K|\) grows. The
small-\(|K|\) portion is much more variable: low-probability bins in the
lower-\(\log_{10}(1+|K|)\) tail change substantially between the two adjacent
steps, whereas the high-mass peak changes relatively little. This is a
qualitative observation from the overlays; no cutoff-specific small-\(|K|\)
divergence has been calculated. The visual tail variability is not Monte
Carlo sampling noise: these runs use deterministic weighted histograms. It
may reflect tail evolution and sensitivity to finite histogram compression
and bin resolution; the current experiment does not separate those effects.

## Reproducibility and limitations

Run the stability and overlay calculation with:

```powershell
python examples\fig3_r5_sg_fixed_distribution.py --metric-csv results\fig3_r5_sg_stability.csv --distribution-plot results\fig3_r5_sg_normalized_distributions.png --metric-plot results\fig3_r5_sg_metrics.png --magnitude-plot-dir results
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

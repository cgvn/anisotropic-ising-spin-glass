# Fig. 3 R5 SG distribution stability

This report saves the R5 distribution progression finding and the follow-up
30-step shape-stability calculation for the two top insets of Fig. 3.

## R5 bracket cases

The boundary search used eight p-bisection steps with deterministic weighted
histograms capped at 90,000 bins. These are numerical bracket endpoints, not
exact tabulated transition points.

| Case | \(K_{xy}\) | \(K_z\) | \(p_{xy}\) | \(p_z\) | SG-side endpoint |
|---|---:|---:|---:|---:|---:|
| Mixed | 2.857142857 | 1.428571429 | 0.2362109375 | 0.2362109375 | SG sink at step 15 in the boundary trace |
| Transverse | 4 | 2 | 0.35846875 | 0 | SG sink at step 13 in the boundary trace |

The corresponding F-side endpoints were \(p=0.236171875\) for the mixed
case and \(p_{xy}=0.358390625,\ p_z=0\) for the transverse case. In the
boundary traces, the F-side sinks occurred at steps 15 and 14, respectively.

![R5 distribution progression at the final F/SG brackets](fig3_r5_distribution_progression.png)

## Thirty-step SG stability results

The two SG-side endpoints were evolved through 30 RG steps. At step 30 both
flows remain classified as spin glass. Their mean absolute couplings continue
to grow, so the full distributions are not fixed in scale:

| Case | Step-30 \(\langle|K_{xy}|\rangle\) | Step-30 \(\langle|K_z|\rangle\) |
|---|---:|---:|
| Mixed | 65,734.7 | 65,736.2 |
| Transverse | 96,699.3 | 96,698.5 |

The shape metrics normalize each directional distribution by its own mean
absolute coupling before comparing signed-log histograms. They compare step
\(n\) against step \(n-1\); KL is \(D_{\mathrm{KL}}(P_n\Vert P_{n-1})\).
Values below are for step 30.

| Case | Shape KL \(P_{xy}/P_z\) (nats) | Shape JS \(P_{xy}/P_z\) (nats) | Shape \(W_1\) \(P_{xy}/P_z\) | \(P_{xy}\)-\(P_z\) shape JS |
|---|---:|---:|---:|---:|
| Mixed | \(1.244\times10^{-5}/8.574\times10^{-5}\) | \(3.111\times10^{-6}/2.143\times10^{-5}\) | \(2.924\times10^{-4}/5.523\times10^{-4}\) | \(3.746\times10^{-7}\) |
| Transverse | \(2.458\times10^{-5}/3.483\times10^{-5}\) | \(6.145\times10^{-6}/8.702\times10^{-6}\) | \(3.543\times10^{-4}/3.264\times10^{-4}\) | \(8.506\times10^{-6}\) |

From steps 16–30, median shape KL values were \(2.606\times10^{-5}\) and
\(3.584\times10^{-5}\) for mixed \(P_{xy}\) and \(P_z\), and
\(2.563\times10^{-5}\) and \(4.229\times10^{-5}\) for transverse \(P_{xy}\)
and \(P_z\). Over the same steps the median per-direction shape JS values
were at most \(1.057\times10^{-5}\), and median shape \(W_1\) values were at
most \(5.523\times10^{-4}\) in signed-log coordinates. These small adjacent
step changes support near-invariance of the normalized shapes at this
resolution, not an exact fixed distribution. Raw-distribution KL remains
around \(0.1\)–\(0.2\) nats in the late steps, consistent with ongoing
scale/runaway evolution.

![Normalized distribution shapes through RG step 30](fig3_r5_sg_normalized_distributions.png)

![KL, JS, and Wasserstein diagnostics through RG step 30](fig3_r5_sg_metrics.png)

The following plots overlay the raw \(|K|\) distributions at steps 29 and 30
separately for the mixed and transverse R5 cases. The plotted coordinate is
\(\log_{10}(1+|K|)\), and each curve is probability mass per equal-width log
bin; vertical scale is logarithmic to show the low-mass tails. The coupling
scale rises from about 50,340 to 65,735 in the mixed case and from 74,050 to
96,699 in the transverse case. The dominant mass profiles overlap closely but
shift toward larger \(|K|\); thin low-mass tails retain more bin-to-bin
variation.

![Mixed R5 SG absolute-coupling distributions at steps 29 and 30](fig3_r5_mixed_sg_absK_overlay.png)

![Transverse R5 SG absolute-coupling distributions at steps 29 and 30](fig3_r5_transverse_sg_absK_overlay.png)

The per-step metrics are in `fig3_r5_sg_stability.csv`; phase, coupling scale,
and sign-mass summaries are in `fig3_r5_sg_stability_step_summaries.csv`.
Reproduce the stability outputs with:

```powershell
python examples\fig3_r5_sg_fixed_distribution.py --metric-csv results\fig3_r5_sg_stability.csv --distribution-plot results\fig3_r5_sg_normalized_distributions.png --metric-plot results\fig3_r5_sg_metrics.png --magnitude-plot-dir results
```

## Method and limitations

KL and JS use smoothed, common signed-log bins spanning \([-30,30]\) with
600 bins and a \(10^{-12}\) pseudocount. \(W_1\) uses the same coordinate
grid. The trajectories use deterministic weighted histograms with the
90,000-histogram cap; histogram compression and finite metric resolution
limit the precision of small late-step divergences. The \(P'_z\) topology is
still an unverified interpretation, so these results do not establish exact
reproduction of the paper's SG fixed distributions or phase diagram.

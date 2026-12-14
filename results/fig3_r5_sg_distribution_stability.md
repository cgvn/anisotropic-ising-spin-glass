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
variation. This raw-coordinate view includes the expected growth in overall
scale and should not by itself be read as a change in fixed-distribution
shape.

![Mixed R5 SG absolute-coupling distributions at steps 29 and 30](fig3_r5_mixed_sg_absK_overlay.png)

![Transverse R5 SG absolute-coupling distributions at steps 29 and 30](fig3_r5_transverse_sg_absK_overlay.png)

### Comparing scale-normalized magnitudes

To remove the expected amplitude growth, each snapshot is now normalized by
its own mean absolute coupling before comparing magnitudes:
\(|K|/\langle|K|\rangle\). Each plot uses
\(\log_{10}(1+|K|/\langle|K|\rangle)\); the step-29 and step-30 curves nearly
overlap throughout the visible range, including the low-magnitude portion.
This substantially reduces the apparent tail variability in the raw
\(|K|\) overlays.

![Mixed R5 SG normalized magnitudes at steps 29 and 30](fig3_r5_mixed_sg_normalized_absK_overlay.png)

![Transverse R5 SG normalized magnitudes at steps 29 and 30](fig3_r5_transverse_sg_normalized_absK_overlay.png)

For the normalized absolute-magnitude histograms, metrics compare step \(n\)
with \(n-1\). Values below are for step 30:

| Case | KL \(P_{xy}/P_z\) (nats) | JS \(P_{xy}/P_z\) (nats) | \(W_1\) \(P_{xy}/P_z\) |
|---|---:|---:|---:|
| Mixed | \(2.714\times10^{-5}/2.202\times10^{-4}\) | \(6.783\times10^{-6}/5.483\times10^{-5}\) | \(2.263\times10^{-4}/4.597\times10^{-4}\) |
| Transverse | \(8.017\times10^{-5}/5.437\times10^{-5}\) | \(2.001\times10^{-5}/1.360\times10^{-5}\) | \(2.805\times10^{-4}/2.212\times10^{-4}\) |

Across steps 16–30, median normalized-magnitude KL values were
\(1.373\times10^{-4}/2.202\times10^{-4}\) for mixed \(P_{xy}/P_z\) and
\(8.017\times10^{-5}/8.550\times10^{-5}\) for transverse \(P_{xy}/P_z\).
Median JS values were at most \(5.483\times10^{-5}\), and median \(W_1\)
values were at most \(4.597\times10^{-4}\) in the normalized log-magnitude
coordinate. These residual changes are small at the histogram resolution;
they do not establish an exact fixed point.

![Normalized-magnitude KL, JS, and Wasserstein distances through 30 steps](fig3_r5_sg_normalized_absK_metrics.png)

### Signed \(K/\langle|K|\rangle\) distributions and Gaussian comparison

The new linear-axis plots retain the sign of each coupling and overlay steps
29 and 30 with a moment-matched Gaussian for each direction. Existing
log-axis plots remain unchanged. The plotted view shows the central 99.9% of
the normalized absolute coupling using 300 equal-width \(K/\langle|K|\rangle\)
bins. RG curves use blue and orange; Gaussian fits use dashed green and
dash-dot purple. The fit and the binned Jensen-Shannon comparison include the
empirical overflow tails.

![Mixed R5 signed normalized distributions with Gaussian fits](fig3_r5_mixed_sg_signed_normalized_gaussian.png)

![Transverse R5 signed normalized distributions with Gaussian fits](fig3_r5_transverse_sg_signed_normalized_gaussian.png)

Across both steps, both R5 cases, and both directions, the fitted means range
from \(-2.4\times10^{-7}\) to \(2.1\times10^{-7}\), and the fitted standard
deviations range from 1.26236 to 1.26241. Skewness is near zero
(\(-3.6\times10^{-6}\) to \(1.04\times10^{-5}\)); excess kurtosis is about
0.1611. With the coarser bins, the binned JS divergence from the
moment-matched Gaussian is 0.00258–0.00338 nats. The normalized distributions
are therefore close to Gaussian in the plotted central range, but not exactly
Gaussian: the positive excess kurtosis indicates modestly heavier tails. The normalized variable
has unit mean absolute value, so an exact zero-mean Gaussian would
have \(\sigma=\sqrt{\pi/2}\approx1.2533\), slightly below the measured value.

This is a distributional comparison, not a statistical normality test:
weighted histogram states are deterministic, so sampling-based p-values would
not be justified. Fit parameters, skewness, kurtosis, visible range, and JS
values are saved in `fig3_r5_sg_gaussian_fit.csv`.

The per-step metrics are in `fig3_r5_sg_stability.csv`; phase, coupling scale,
and sign-mass summaries are in `fig3_r5_sg_stability_step_summaries.csv`.
Reproduce the stability outputs with:

```powershell
python examples\fig3_r5_sg_fixed_distribution.py --metric-csv results\fig3_r5_sg_stability.csv --distribution-plot results\fig3_r5_sg_normalized_distributions.png --metric-plot results\fig3_r5_sg_metrics.png --magnitude-plot-dir results --normalized-magnitude-metric-plot results\fig3_r5_sg_normalized_absK_metrics.png --signed-linear-plot-dir results --gaussian-fit-csv results\fig3_r5_sg_gaussian_fit.csv
```

## Method and limitations

KL and JS use smoothed, common signed-log bins spanning \([-30,30]\) with
600 bins and a \(10^{-12}\) pseudocount. \(W_1\) uses the same coordinate
grid. The normalized-magnitude metrics use 600 bins over
\(\log_{10}(1+|K|/\langle|K|\rangle)\in[0,30]\), also with a
\(10^{-12}\) pseudocount for KL and JS. The trajectories use deterministic
weighted histograms with the 90,000-histogram cap; histogram compression and
finite metric resolution limit the precision of small late-step divergences.
The \(P'_z\) topology is still an unverified interpretation, so these results
do not establish exact reproduction of the paper's SG fixed distributions or
phase diagram.

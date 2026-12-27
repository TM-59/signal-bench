# 6. QAM over a noisy channel

Sending several bits at once means choosing one of many points in the plane of two carriers in quadrature. For the same energy the points lie closer together the more there are, and noise carries a received point over to a neighbour more often. The model sends random symbols through a channel with Gaussian noise, counts the errors and compares the count with the exact rate. Every measured number quoted here is taken from the output of `make test` or from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S13 — The square constellation

**Statement.** Square $M$-QAM puts $\sqrt M$ evenly spaced levels on each of the two carriers. With the mean energy $E_s = 1$ neighbours are

$$d = \sqrt{\frac{6}{M - 1}}$$

apart, and the most likely symbol for a received point is the nearest one. The levels are numbered by a Gray code, so neighbours differ in one bit.

![A received 16-QAM constellation](figures/qam-constellation.svg)

*Figure: 16-QAM at $E_s / N_0 = 17$ dB: 1500 received points and the 16 points of `qam_point`.*

**Assumptions and where they break.** All symbols are equally likely; the receiver knows the carrier phase, the amplitude and the instants of the symbols. The largest energy exceeds the mean, by a factor of 1.8 for 16-QAM, which an amplifier has to carry without distortion.

**Derivation outline.** Levels at $\pm d/2, \pm 3d/2, \dots$ have the mean square $(M - 1)d^2 / 12$ per carrier; two carriers together give $(M - 1)d^2 / 6 = 1$. For Gaussian noise of equal variance on both carriers the likelihood falls with the distance. See Proakis and Salehi, *Digital Communications*, sections 3.2 and 4.3.

**Code.** `qam_point` and `qam_decide` in `src/qam.c`.

**Check.** `test_qam_constellation`: for $M$ = 4, 16, 64, 256 and 1024 the mean energy is 1 and the least distance $d$ to $10^{-12}$, and each of the 1364 points is decided as itself, also when moved by $0.499\,d$ on both carriers. `test_qam_refusals`: unsupported sizes, symbols, ratios and lengths are refused, and a run repeats with its seed.

## S14 — Symbol error rate against E_s/N₀

**Statement.** With noise of the density $N_0$, that is the variance $N_0 / 2$ on each carrier,

$$P_s = 1 - (1 - p)^2, \qquad p = 2\left(1 - \frac{1}{\sqrt M}\right) Q\!\left(\sqrt{\frac{3}{M - 1}\,\frac{E_s}{N_0}}\right), \qquad Q(x) = \frac12\operatorname{erfc}\frac{x}{\sqrt2}.$$

The formula is exact. With the Gray code and few errors the bit error rate is about $P_s / \log_2 M$.

![Symbol error rate of 4-, 16- and 64-QAM](figures/qam-error-rate.svg)

*Figure: $\log_{10} P_s$ against $E_s / N_0$ from the formula (lines) and from `qam_simulate` with $10^6$ symbols a point (dots).*

**Assumptions and where they break.** Those of S13; the noise is white and Gaussian, successive symbols do not run into one another, and there is no fading, which would make the rate fall far more slowly with $E_s / N_0$.

**Derivation outline.** On one carrier an inner level is lost when the noise exceeds $d/2$ in either direction, an outer one in one direction only, which averages to $p = 2(1 - 1/\sqrt M)\,Q(d / 2\sigma)$ with $\sigma^2 = N_0/2$; the carriers are independent, and both have to be right. See Proakis and Salehi, *Digital Communications*, section 4.3.

**Code.** `qam_simulate` in `src/qam.c` draws symbols and Gaussian noise from a seeded generator, adds and decides.

**Check.** `test_qam_symbol_errors`: 4-, 16- and 64-QAM at the five ratios for which $d / 2\sigma$ = 1, 1.5, 2, 2.5, 3, with $10^6$ symbols each and seeds fixed in advance: each count of errors lies within the 99.9 % interval of a binomial count with the rate $P_s$ (3.29 standard deviations), and the sum of the 15 squared deviations is below 37.7, the 99.9 % point of $\chi^2$ with 15 degrees of freedom. A correct simulation would fail the first for about 1 in 67 choices of the seeds. `test_qam_gray_code`: all 140 pairs of neighbours differ in one bit; for 16-QAM at $d/2\sigma = 3$ the bit errors are at most 1 % more than the symbol errors. Measured: the largest deviation is 2.74 standard deviations (16-QAM, 16.5 dB: 0.003872 against 0.004046), the sum of squares 20.9. With these seeds 13 of the 15 deviations are negative, and together they lean by 2.8 standard deviations. To see whether that is a flaw of the simulation, the 15 cases were run once by hand with $2 \times 10^7$ symbols each and other seeds, where a real bias of this size would show as more than ten standard deviations: together they came out at +0.5, so it is chance.

# 1. Sampling theorem and aliasing

A digital system sees a signal only at the sampling instants $t_i = i / f_s$. The sampling theorem says that a signal whose spectrum lies below $f_s / 2$ (the Nyquist frequency) is fixed by its samples; the other side of the same coin is aliasing: a tone above $f_s / 2$ produces exactly the samples of a tone below it, and appears at that lower frequency. Wagon wheels turning backwards on film, the beat of a fan under a flickering light and the anti-aliasing filter in front of every analogue-to-digital converter are the same fact. The model samples tones, computes their spectrum and measures where the peak lands. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — A tone at f appears at |f − k f_s|

**Statement.** Sampled at $f_s$, a tone of frequency $f \ge 0$ appears at the alias frequency

$$f_a = \lvert f - k f_s \rvert, \qquad k = \operatorname{round}(f / f_s), \qquad 0 \le f_a \le \frac{f_s}{2}.$$

A tone with $f < f_s / 2$ has $k = 0$ and keeps its frequency. As $f$ rises, $f_a$ rises to $f_s / 2$, falls back to 0 at $f = f_s$, and so on: the frequency axis is folded like a paper strip at every multiple of $f_s / 2$. When $f_a$ falls on a bin, $f_a = m f_s / n$ for a whole number $m$, the largest magnitude of the spectrum of the $n$ samples is at bin $m$.

![Apparent frequency against the frequency of the tone](figures/folding.svg)

*Figure: the alias frequency $f_a$ against the frequency $f$ of the tone for $f_s = 1024$ Hz, $f$ from 0 to $3 f_s$, from the formula (line) and measured as the largest bin of `spectrum` of 1024 samples (dots, every 32 Hz). The dashed line marks $f_s / 2$.*

**Assumptions and where they break.** The sampling is ideal: instantaneous, at exactly evenly spaced instants, with no quantisation. A real converter has an aperture, clock jitter and a finite number of bits; jitter turns into noise that grows with $f$. The tone lasts forever, or at least over the whole record; a record that does not hold a whole number of periods leaks into neighbouring bins (S02). At $f_a = 0$ and $f_a = f_s / 2$ the samples depend on the phase: at $f_s / 2$ they are $\cos \varphi \cdot (-1)^i$, which vanish for $\varphi = \pi / 2$; the checks use $\varphi = 0.3$ rad.

**Derivation outline.** For every whole number $k$ and every sample index $i$, $2\pi f i / f_s = 2\pi (f - k f_s) i / f_s + 2\pi k i$, and the last term is a whole number of turns; so $x_i = \cos(2\pi (f - k f_s) i / f_s + \varphi)$ for every $k$. Choosing $k$ nearest $f / f_s$ makes $\lvert f - k f_s \rvert \le f_s / 2$, and a cosine is even, so the samples are those of a tone at $f_a$ (with the phase sign of S02). On a bin, $f_a = m f_s / n$, the samples are a whole number $m$ of periods in the record, and the DFT of $\cos(2\pi m i / n + \varphi)$ is $\frac{n}{2} e^{\pm \mathrm{i}\varphi}$ at bins $m$ and $n - m$ and zero elsewhere. See Oppenheim and Schafer, *Discrete-Time Signal Processing*, sections 4.2 and 8.6, and Shannon, *Proceedings of the IRE* 37 (1949) 10–21.

**Code.** `alias_frequency` in `src/sampling.c` folds $f$ with the nearest $k$; `sample_tone` writes the samples, reducing $f i$ modulo $f_s$ before multiplying by $2\pi / f_s$ to keep the argument small; `spectrum` returns $\lvert X_k \rvert$, $k = 0, \dots, n/2$, by a radix-2 FFT (S03).

**Check.** `test_alias_on_bins`: for every whole-hertz tone from 0 to 3072 Hz ($f_s = 1024$ Hz, $n = 1024$, so one bin is 1 Hz), `alias_frequency` agrees with the folding written in the test to 10⁻⁹ Hz, and the largest bin of `spectrum` of the samples is the bin of $f_a$; all 3073 tones are compared. Measured: the formula agrees exactly (700 Hz gives 324 Hz, 1500 Hz gives 476 Hz, 2048 Hz gives 0 Hz and 2560 Hz gives 512 Hz), and the largest bin is at the alias for 3073 of 3073 tones.

## S02 — The samples of a tone and of its alias coincide; the measured peak between bins

**Statement.** With $k$ and $f_a$ as in S01 and $s = \operatorname{sign}(f - k f_s)$,

$$\cos\!\left(2\pi f \frac{i}{f_s} + \varphi\right) = \cos\!\left(2\pi f_a \frac{i}{f_s} + s \varphi\right) \quad \text{for every sample index } i,$$

so no processing of the samples, however clever, can tell the tone from its alias: the information that $f$ was above $f_s / 2$ is gone. In particular, when $f_a$ falls between bins, a peak estimate that is correct for tones below $f_s / 2$ measures $f_a$, not $f$. The estimate used here multiplies the samples by a Hann window $w_i = \frac{1}{2} \bigl(1 - \cos(2\pi i / n)\bigr)$, takes the largest bin $m$ of the spectrum and fits a parabola through the log magnitudes at $m - 1$, $m$, $m + 1$; its vertex lies within 0.05 bin of $f_a$ when $f_a$ is at least 4 bins from 0 and from $f_s / 2$.

![A 9 Hz tone and its 1 Hz alias sampled at 10 Hz](figures/samples.svg)

*Figure: a 9 Hz tone (line) and its 1 Hz alias (line), both drawn from `sample_tone` at 1000 Hz, and the samples of the 9 Hz tone at $f_s = 10$ Hz (dots), which lie on both curves.*

**Assumptions and where they break.** Those of S01. The identity is exact in arithmetic; in floating point the argument $2\pi f i / f_s$ is rounded, which the code limits by reducing $f i$ modulo $f_s$ first. The Hann interpolation bias is a property of the window shape, at most 0.016 bin for a lone tone; near 0 and $f_s / 2$ the tone overlaps its mirror image at $-f_a$ or $f_s - f_a$ and the estimate is pulled towards the edge, which is why the check keeps 4 bins away. A second tone or noise would bias it further.

**Derivation outline.** The identity is the first step of S01 with the evenness of the cosine: if $f - k f_s = -f_a$, then $\cos(-2\pi f_a i / f_s + \varphi) = \cos(2\pi f_a i / f_s - \varphi)$. For the estimate: the Hann window's transform near its main lobe is $W(d) \propto \operatorname{sinc}(d) / (1 - d^2)$, $d$ the distance from the tone in bins; its logarithm is close to a parabola over $\lvert d \rvert \le 1.5$, and evaluating $\delta = \frac{1}{2} (\ln \lvert X_{m-1} \rvert - \ln \lvert X_{m+1} \rvert) / (\ln \lvert X_{m-1} \rvert - 2 \ln \lvert X_m \rvert + \ln \lvert X_{m+1} \rvert)$ for true offsets from 0 to 0.5 bin gives a largest error of 0.016 bin. See Harris, *Proceedings of the IEEE* 66 (1978) 51–83, on windows, and Smith, *Spectral Audio Signal Processing*, on quadratic interpolation of spectral peaks.

**Code.** `sample_tone` in `src/sampling.c` as in S01; `peak_frequency` windows the samples, calls the FFT, takes the largest bin in $0..n/2$ and refines it by the parabola; at bin 0 and bin $n/2$ the mirror bin stands in for the missing neighbour, which leaves the estimate on the bin.

**Check.** `test_samples_coincide`: for 400 tones spread over 0 to $3 f_s$ and not on bins, the 1024 samples from `sample_tone` agree with $\cos(2\pi f_a i / f_s + s\varphi)$ evaluated in the test to 10⁻⁹, and all 400 are compared. `test_peak_off_bins`: for those of the 400 tones whose alias lies at least 4 bins from 0 and from $f_s / 2$ (at least 380 of them), `peak_frequency` is within 0.05 bin of $f_a$. Measured: samples within $2.0 \times 10^{-12}$ of the alias over all 400 tones (and $2.2 \times 10^{-16}$ for the 9 Hz tone of the figure); 394 tones have their alias at least 4 bins from the edges, and their largest peak error is 0.0160 bin, the interpolation bias of the window; for 700.3 Hz the measured peak is 323.6840 Hz against the alias 323.7000 Hz.

## S03 — The spectrum: the FFT equals the DFT, and Parseval's theorem

**Statement.** For $n$ a power of two, the radix-2 decimation-in-time FFT returns the DFT sums $X_k = \sum_i x_i e^{-2\pi \mathrm{i}\, k i / n}$, and for a real signal

$$\sum_{i=0}^{n-1} x_i^2 = \frac{1}{n} \sum_{k=0}^{n-1} \lvert X_k \rvert^2 = \frac{1}{n} \Bigl( \lvert X_0 \rvert^2 + 2 \sum_{k=1}^{n/2-1} \lvert X_k \rvert^2 + \lvert X_{n/2} \rvert^2 \Bigr).$$

![Spectrum of a 700.3 Hz tone sampled at 1024 Hz](figures/spectrum.svg)

*Figure: the level $L_k = 20 \log_{10} \lvert X_k \rvert$ (dB) of the Hann-windowed spectrum of a 700.3 Hz tone sampled at 1024 Hz ($n = 1024$), from `spectrum` (line) and from the DFT sums (dots), between 300 and 350 Hz. The dashed line marks the predicted alias $f_a = 323.7$ Hz.*

**Assumptions and where they break.** $n$ is a power of two; other lengths need a mixed-radix or Bluestein FFT, which is not provided. The FFT error grows slowly, as $\varepsilon \log_2 n$, against $\varepsilon\, n$ for the plain sums; the twiddle factors are computed directly by `cos` and `sin` for each stage, not by recurrence, which would add error.

**Derivation outline.** Splitting the sum into even and odd $i$ gives $X_k = E_k + e^{-2\pi \mathrm{i} k / n} O_k$ and $X_{k + n/2} = E_k - e^{-2\pi \mathrm{i} k / n} O_k$, with $E$ and $O$ the DFTs of length $n / 2$ of the even and odd samples; repeating $\log_2 n$ times gives the FFT (Cooley and Tukey, *Mathematics of Computation* 19 (1965) 297–301). Parseval's theorem follows from the orthogonality $\sum_i e^{2\pi \mathrm{i} (k - l) i / n} = n\, \delta_{kl}$, and for a real signal $\lvert X_{n-k} \rvert = \lvert X_k \rvert$, which folds the sum onto $0..n/2$.

**Code.** `spectrum` in `src/sampling.c` copies the samples into a complex array in bit-reversed order, runs the butterflies stage by stage and returns $\lvert X_k \rvert$ for $k = 0, \dots, n/2$; it returns $-1$ when $n$ is below 2 or not a power of two.

**Check.** `test_fft_matches_dft`: for 20 seeded random signals of each length $n = 8$, 64 and 1024, the largest difference between `spectrum` and the magnitude of the DFT sums written in the test is at most 10⁻¹² of the largest DFT magnitude, and Parseval's theorem holds to 10⁻¹² of $\sum_i x_i^2$; all 60 signals are compared. Measured: largest FFT difference $2.0 \times 10^{-15}$ of the largest magnitude ($1.2 \times 10^{-15}$ on the bins of the figure) and largest Parseval difference $3.1 \times 10^{-15}$; 10 of 10 bad calls refused and 5 of 5 valid calls succeeded. `test_rejects_bad_input`: the bad arguments of the table in the [handbook index](README.md) are refused while the valid calls succeed.

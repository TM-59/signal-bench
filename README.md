# signal-bench

Signal processing and communications in C11: sampling, filters, spectra, modulation, channel capacity and error-correcting codes, each checked against theory.

Plain C11 with only `libm`. Every law, formula or theorem the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with a figure, the function that implements it and the test that checks it numerically.

## Models

### Sampling theorem and aliasing

Sampled at $f_s$, a tone of frequency $f$ produces exactly the samples of a tone at the alias frequency $f_a = \lvert f - k f_s \rvert$, $k$ the integer nearest $f / f_s$, which lies in $[0, f_s / 2]$; only tones below the Nyquist frequency $f_s / 2$ keep their frequency. `sample_tone` samples a tone, `spectrum` computes its magnitude spectrum by a radix-2 FFT, `peak_frequency` measures the spectral peak (Hann window and a parabola through the log magnitudes), and `alias_frequency` predicts where it lands ([src/sampling.c](src/sampling.c), theory in [docs/theory/01-sampling-aliasing.md](docs/theory/01-sampling-aliasing.md)).

![Apparent frequency against the frequency of the tone](docs/theory/figures/folding.svg)

![A 9 Hz tone and its 1 Hz alias sampled at 10 Hz](docs/theory/figures/samples.svg)

What `make test` compares with theory (measured on the current code; $f_s = 1024$ Hz and 1024 samples, so one bin is 1 Hz):

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| Every whole-hertz tone from 0 to 3072 Hz: largest bin of the spectrum | at the predicted alias for 3073 of 3073 tones | $\lvert f - k f_s \rvert$ | exact bin |
| The same tones: alias formula against the folding written in the test | exact (e.g. 700 Hz gives 324 Hz, 2560 Hz gives 512 Hz) | $f \bmod f_s$, mirrored above $f_s / 2$ | 10⁻⁹ Hz |
| 400 tones between bins up to $3 f_s$: samples against the alias | largest difference $2.0 \times 10^{-12}$ | $\cos(2\pi f_a i / f_s \pm \varphi)$ | 10⁻⁹ |
| 394 of those with the alias at least 4 bins from the edges: measured peak | within 0.0160 bin (700.3 Hz measured at 323.6840 Hz against 323.7000 Hz) | $f_a$, with an interpolation bias of at most 0.016 bin | 0.05 bin |
| 60 random signals of 8, 64 and 1024 samples: FFT against the DFT sums | largest difference $2.0 \times 10^{-15}$ of the largest magnitude | the DFT sums | 10⁻¹² |
| The same signals: Parseval's theorem | largest difference $3.1 \times 10^{-15}$ | $\sum_i x_i^2 = \frac{1}{n} \sum_k \lvert X_k \rvert^2$ | 10⁻¹² |
| Bad arguments | 10 of 10 refused, 5 of 5 valid calls succeeded | refused | exact |

### FIR filters by windowing

`fir_lowpass` cuts the endless response of the ideal low-pass off with a rectangular, Hann, Hamming or Blackman window, and `fir_amplitude` evaluates the result; the ripple is a property of the window and the transition shrinks as one over the order ([src/fir.c](src/fir.c), theory in [docs/theory/02-fir-windowing.md](docs/theory/02-fir-windowing.md)).

![Amplitude of low-pass filters of order 100 by four windows](docs/theory/figures/fir-response.svg)

| Window | Least attenuation of 9 designs | Table | Transition width times the order | Limit of a long filter |
|---|---|---|---|---|
| rectangular | 20.86 dB | 21 dB | 0.9219 | 0.9219 |
| Hann | 43.94 dB | 44 dB | 3.1240 | 3.1240 |
| Hamming | 53.86 dB | 53 dB | 3.3297 | 3.3297 |
| Blackman | 75.27 dB | 74 dB | 5.5869 | 5.5869 |

The test asks for the table's attenuation less 0.5 dB for its rounding, and for the width within 1 %.

### IIR filters by the bilinear transform

`butterworth_lowpass` moves the analog Butterworth low-pass to the sampled world and pre-warps its cutoff, `iir_gain` evaluates the filter and `iir_filter` runs it ([src/iir.c](src/iir.c), theory in [docs/theory/03-iir-bilinear.md](docs/theory/03-iir-bilinear.md)).

![Where the −3 dB point falls with and without pre-warping](docs/theory/figures/iir-warping.svg)

| Check | Measured | Tolerance |
|---|---|---|
| −3 dB point of 80 filters, orders 1 to 10, $f_c / f_s$ from 0.001 to 0.45 | at the design frequency within $4.9 \times 10^{-14}$ | 0.1 % |
| The same without pre-warping | at $(f_s / \pi) \arctan(\pi f_c / f_s)$ within $2.7 \times 10^{-14}$ | 0.1 % |
| Gain at 500 frequencies against the Butterworth formula | within $1.1 \times 10^{-11}$ | $1 \times 10^{-9}$ |
| Sine at the cutoff run through the filter | amplitude $1 / \sqrt 2$ within $1.0 \times 10^{-14}$ | $1 \times 10^{-9}$ |

### Spectral analysis with windows

`window_response` evaluates how a tone leaks through a window, `window_noise_bandwidth` how much noise a bin collects, and `windowed_amplitude` reads the amplitude at any frequency from a windowed record ([src/window.c](src/window.c), theory in [docs/theory/04-spectral-windows.md](docs/theory/04-spectral-windows.md)).

![Leakage of four windows](docs/theory/figures/window-transforms.svg)

| Window | Highest sidelobe | Known value | Noise bandwidth | 6 dB width |
|---|---|---|---|---|
| rectangular | −13.26 dB | −13 dB | 1.0000 bins | 1.2067 bins |
| Hann | −31.47 dB | −32 dB | 1.5000 bins | 2.0000 bins |
| Hamming | −42.67 dB | −43 dB | 1.3628 bins | 1.8152 bins |
| Blackman | −58.11 dB | −58 dB | 1.7268 bins | 2.2988 bins |

The sidelobes are within 0.001 dB of the transform of a long window (tolerance 0.05 dB); the known values are those of Harris (1978), in whole decibels.

### Amplitude and frequency modulation

`am_signal` and `fm_signal` modulate a carrier with a tone, and `occupied_bandwidth` measures the band that holds a given share of the power ([src/modulation.c](src/modulation.c), theory in [docs/theory/05-modulation.md](docs/theory/05-modulation.md)).

![Lines of an FM signal with the modulation index 5](docs/theory/figures/fm-lines.svg)

| Check | Measured | Tolerance |
|---|---|---|
| AM, three depths: amplitudes 1 and $m/2$, 0 in every other bin | within $1.2 \times 10^{-16}$ | $1 \times 10^{-10}$ |
| FM, six modulation indices: amplitudes $\lvert J_k(\beta) \rvert$ | within $1.4 \times 10^{-15}$ | $1 \times 10^{-10}$ |
| Power inside Carson's band $2(\beta + 1)f_m$, $\beta = 1, 2, \dots, 20$ | 99.9 % down to 98.7 % | at least 98 % |

### QAM over a noisy channel

`qam_simulate` sends random symbols of a square constellation through Gaussian noise and counts symbol and bit errors ([src/qam.c](src/qam.c), theory in [docs/theory/06-qam-noise.md](docs/theory/06-qam-noise.md)).

![Symbol error rate of 4-, 16- and 64-QAM against Es/N0](docs/theory/figures/qam-error-rate.svg)

| Check | Measured | Tolerance |
|---|---|---|
| Symbol errors of 4-, 16- and 64-QAM at five ratios $E_s / N_0$, $10^6$ symbols each, against $1 - (1 - p)^2$ | all 15 within 2.74 standard deviations | 3.29 (99.9 % interval) |
| Sum of the 15 squared deviations | 20.9 | 37.7 (99.9 % point of $\chi^2$) |
| Neighbours that differ in one bit | 140 of 140 | all |

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (a few seconds)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Signal processing and communications: Shannon channel capacity, Hamming codes, Matched filter detection.

## License

MIT, see [LICENSE](LICENSE).

# Theory handbook

Why the models are correct, from the repository alone: every law and formula the code relies on, each stated in Markdown **with a figure**, its assumptions, a derivation outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: a tone of frequency $f \ge 0$ (Hz) and phase $\varphi$ is $x(t) = \cos(2\pi f t + \varphi)$; sampling at $f_s$ gives $x_i = x(i / f_s)$, $i = 0, \dots, n - 1$. The discrete Fourier transform (DFT) is $X_k = \sum_{i=0}^{n-1} x_i\, e^{-2\pi \mathrm{i}\, k i / n}$, and bin $k$ sits at the frequency $k f_s / n$; for a real signal only $k = 0, \dots, n/2$ carry information. One bin is $f_s / n$.
- The reference values are written out in the tests independently of `src/`: for the sampled tones the folding of $f$ into $[0, f_s/2]$ as $r = f \bmod f_s$, then $\min(r, f_s - r)$, and the DFT as the plain sum above.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Sampling theorem and aliasing](01-sampling-aliasing.md) — where a sampled tone appears in the spectrum, why its samples cannot be told from those of its alias, and the spectrum used to measure it
2. [FIR filter design by windowing](02-fir-windowing.md) — the ripple a window leaves beside the edge, and how wide the transition is
3. [IIR filters by the bilinear transform](03-iir-bilinear.md) — a Butterworth filter moved from analog to sampled, and the pre-warping that keeps its cutoff in place
4. [Spectral analysis with windows](04-spectral-windows.md) — which tones a finite record hides, and which it merges
5. [Amplitude and frequency modulation](05-modulation.md) — the lines beside the carrier, and how wide a band they fill
6. [QAM over a noisy channel](06-qam-noise.md) — how often noise turns one symbol into another

## How the pieces depend on each other

```mermaid
flowchart TD
    S03["S03 the FFT equals the DFT; Parseval"] --> S01["S01 a tone at f shows its peak at |f - k f_s|, k the integer nearest f / f_s"]
    S02["S02 the samples of f and of its alias coincide"] --> S01
    S03 --> S02
    S04["S04 windowed sinc: the ripple depends on the window, not on the length"] --> S05["S05 transition width = 2 u / M"]
    S06["S06 bilinear transform of the Butterworth low-pass: tan(pi f / f_s) in place of the frequency"] --> S07["S07 pre-warping puts the -3 dB point at f_c"]
    S03 --> S08["S08 leakage: a tone appears as the transform of the window"]
    S08 --> S09["S09 resolution: 6 dB width and noise bandwidth"]
    S08 --> S04
    S03 --> S10["S10 AM: lines at f_c - f_m and f_c + f_m"]
    S03 --> S11["S11 FM: lines with the amplitudes of the Bessel functions"]
    S11 --> S12["S12 Carson: 2 (beta + 1) f_m holds 98 % of the power"]
    S13["S13 square constellation: neighbours sqrt(6 / (M - 1)) apart, Gray code"] --> S14["S14 symbol error rate against Es / N0"]
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | Sampled at $f_s$, a tone of frequency $f$ appears at the alias frequency $f_a = \lvert f - k f_s \rvert$, $k$ the integer nearest $f / f_s$, which lies in $[0, f_s/2]$; a tone below $f_s / 2$ keeps its frequency, and the spectral peak of the samples sits at $f_a$ | [1](01-sampling-aliasing.md) | `figures/folding.svg` | `src/sampling.c#alias_frequency`, `src/sampling.c#sample_tone`, `src/sampling.c#spectrum` | `tests/test_sampling.c#test_alias_on_bins` |
| S02 | The samples of $\cos(2\pi f t + \varphi)$ equal those of $\cos(2\pi f_a t \pm \varphi)$ (the sign of $f - k f_s$), so no processing of the samples can tell the two apart; with a Hann window and a parabola through the log magnitudes, the measured peak of a tone between bins lies within 0.05 bin of $f_a$ | [1](01-sampling-aliasing.md) | `figures/samples.svg` | `src/sampling.c#sample_tone`, `src/sampling.c#peak_frequency` | `tests/test_sampling.c#test_samples_coincide`, `tests/test_sampling.c#test_peak_off_bins` |
| S03 | The radix-2 fast Fourier transform gives the DFT sums, and Parseval's theorem $\sum_i x_i^2 = \frac{1}{n} \sum_{k=0}^{n-1} \lvert X_k \rvert^2$ holds | [1](01-sampling-aliasing.md) | `figures/spectrum.svg` | `src/sampling.c#spectrum` | `tests/test_sampling.c#test_fft_matches_dft`, `tests/test_sampling.c#test_rejects_bad_input` |
| S04 | The low-pass $h_i = w_i \sin(2\pi f_c (i - M/2)) / (\pi(i - M/2))$ has beside its edge a largest error $\delta$ that depends on the window only: 21, 44, 53 and 74 dB in the tables for the rectangular, Hann, Hamming and Blackman windows | [2](02-fir-windowing.md) | `figures/fir-response.svg` | `src/fir.c#fir_lowpass`, `src/fir.c#fir_amplitude`, `src/window.c#window_fill` | `tests/test_fir.c#test_fir_meets_specification`, `tests/test_fir.c#test_fir_ripple_limit`, `tests/test_fir.c#test_fir_symmetry_and_refusals` |
| S05 | The amplitude falls from $1 - \delta$ to $\delta$ over $2u_\delta / M$, with $u_\delta$ a constant of the window, and is $\frac12$ at $f_c$ | [2](02-fir-windowing.md) | `figures/fir-edge.svg` | `src/fir.c#fir_lowpass` | `tests/test_fir.c#test_fir_transition_width` |
| S06 | The substitution $s = 2f_s(1 - z^{-1})/(1 + z^{-1})$ turns the Butterworth low-pass of the order $N$ into a stable filter with $\lvert H \rvert^2 = 1/\big(1 + (\tan(\pi f/f_s)/\tan(\pi f_c/f_s))^{2N}\big)$ | [3](03-iir-bilinear.md) | `figures/iir-orders.svg` | `src/iir.c#butterworth_lowpass`, `src/iir.c#iir_gain`, `src/iir.c#iir_filter` | `tests/test_iir.c#test_iir_butterworth_response`, `tests/test_iir.c#test_iir_stable`, `tests/test_iir.c#test_iir_runs`, `tests/test_iir.c#test_iir_refusals` |
| S07 | The analog frequency $F$ moves to $(f_s/\pi)\arctan(\pi F/f_s)$; designed for $(f_s/\pi)\tan(\pi f_c/f_s)$, the filter has its −3 dB point at $f_c$ | [3](03-iir-bilinear.md) | `figures/iir-warping.svg` | `src/iir.c#butterworth_lowpass` | `tests/test_iir.c#test_iir_half_power_point` |
| S08 | Through a window a tone appears as the window's transform: zeros on the bins beyond the main lobe, sidelobes of −13.3, −31.5, −42.7 and −58.1 dB for the rectangular, Hann, Hamming and Blackman windows, falling by 6, 18, 6 and 18 dB per octave | [4](04-spectral-windows.md) | `figures/window-transforms.svg` | `src/window.c#window_fill`, `src/window.c#window_response`, `src/window.c#windowed_amplitude` | `tests/test_window.c#test_window_sidelobes`, `tests/test_window.c#test_window_fall_off`, `tests/test_window.c#test_window_weak_tone`, `tests/test_window.c#test_window_refusals` |
| S09 | Two equal tones in phase in the middle of the record show less half way between them than one tone alone when further apart than the 6 dB width; the noise bandwidth is $n\sum w_i^2 / (\sum w_i)^2 = (a_0^2 + \frac12(a_1^2 + a_2^2))/a_0^2$ bins | [4](04-spectral-windows.md) | `figures/window-resolution.svg` | `src/window.c#window_noise_bandwidth`, `src/window.c#windowed_amplitude` | `tests/test_window.c#test_window_widths`, `tests/test_window.c#test_window_resolution` |
| S10 | $(1 + m\cos 2\pi f_m t)\cos 2\pi f_c t$ has the carrier and two lines of the amplitude $m/2$ at $f_c \pm f_m$, which hold $m^2/(2 + m^2)$ of the power | [5](05-modulation.md) | `figures/am-lines.svg` | `src/modulation.c#am_signal` | `tests/test_modulation.c#test_am_lines`, `tests/test_modulation.c#test_modulation_refusals` |
| S11 | $\cos(2\pi f_c t + \beta\sin 2\pi f_m t)$ has lines of the amplitudes $\lvert J_k(\beta) \rvert$ at $f_c \pm kf_m$ | [5](05-modulation.md) | `figures/fm-lines.svg` | `src/modulation.c#fm_signal` | `tests/test_modulation.c#test_fm_lines` |
| S12 | The band $2(\beta + 1)f_m$ holds at least 98 % of the power of an FM signal for $\beta = 1, 2, \dots, 20$ | [5](05-modulation.md) | `figures/fm-carson.svg` | `src/modulation.c#occupied_bandwidth` | `tests/test_modulation.c#test_fm_carson` |
| S13 | Square $M$-QAM with the mean energy 1 has neighbours $\sqrt{6/(M - 1)}$ apart; the nearest point is the most likely symbol | [6](06-qam-noise.md) | `figures/qam-constellation.svg` | `src/qam.c#qam_point`, `src/qam.c#qam_decide` | `tests/test_qam.c#test_qam_constellation`, `tests/test_qam.c#test_qam_refusals` |
| S14 | In Gaussian noise $P_s = 1 - (1 - p)^2$ with $p = 2(1 - 1/\sqrt M)\,Q(\sqrt{3E_s/((M - 1)N_0)})$ | [6](06-qam-noise.md) | `figures/qam-error-rate.svg` | `src/qam.c#qam_simulate` | `tests/test_qam.c#test_qam_symbol_errors`, `tests/test_qam.c#test_qam_gray_code` |

## Checks and tolerances

For the sampled tones the test signal is sampled at $f_s = 1024$ Hz with $n = 1024$ samples, so one bin is 1 Hz, and the phase is $\varphi = 0.3$ rad. Every output starts filled with NaN, a value that is not a number counts as a failure, and every comparison needs all its values finite and all its tones compared.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_alias_on_bins` | every whole-hertz tone from 0 to 3072 Hz ($3 f_s$, 3073 tones): `alias_frequency` against the folding written in the test, and the frequency of the largest bin of `spectrum` against it; all 3073 compared | 10⁻⁹ Hz (the folding of whole numbers is exact); exact bin |
| `test_samples_coincide` | 400 tones between 0 and $3 f_s$, not on bins: the 1024 samples of each against $\cos(2\pi f_a i / f_s \pm \varphi)$ evaluated in the test; all 400 compared | 10⁻⁹ (rounding of an argument up to about $2 \times 10^{4}$ rad) |
| `test_peak_off_bins` | the same 400 tones, those whose alias lies at least 4 bins from 0 and from $f_s / 2$: `peak_frequency` against $f_a$; at least 380 compared | 0.05 bin (the interpolation bias of the Hann window is at most 0.016 bin) |
| `test_fft_matches_dft` | 20 seeded random signals of $n = 8$, 64 and 1024: $\max_k \lvert X_k - X_k^\text{DFT} \rvert$ over $\max_k \lvert X_k^\text{DFT} \rvert$, and Parseval's theorem relative to $\sum_i x_i^2$; all 60 compared | 10⁻¹²; 10⁻¹² |
| `test_rejects_bad_input` | `alias_frequency` gives NaN for $f_s = 0$, $f_s < 0$, $f < 0$ and a NaN frequency; `sample_tone` returns $-1$ for $n = 0$, $f_s = 0$ and $f < 0$; `spectrum` returns $-1$ for $n = 1$ and $n = 1000$ (not a power of two); `peak_frequency` gives NaN for $n = 1000$ (10 bad calls); and five valid calls (the alias of 700 Hz is 324 Hz, a tone, spectra of 1024 and 2 samples, the peak of the 700 Hz tone at 324 Hz within 10⁻⁹ Hz) succeed | exact |
| `test_fir_meets_specification` | 36 filters (four windows, $M = 100, 200, 400$, $f_c = 0.2, 0.25, 0.3$): the largest deviation in both bands against 21, 44, 53, 74 dB | at least the table less 0.5 dB |
| `test_fir_ripple_limit` | $M = 400$, $f_c = 0.25$, four windows: the deviation of each band against the limit $\delta$ from the sine integral | 0.5 dB |
| `test_fir_transition_width` | $f_c = 0.25$, four windows: the width at $M = 400$ against $2u_\delta$ and against the table; $A(f_c)$ against $\frac12$ for three orders | 1 %; 0.15; 0.003 |
| `test_fir_symmetry_and_refusals` | $h_i = h_{M-i}$; the middle coefficient against $2f_c$; bad orders, cutoffs, windows and frequencies | exact; 10⁻¹⁵; exact |
| `test_iir_half_power_point` | 80 filters (orders 1 to 10, eight ratios $f_c/f_s$ from 0.001 to 0.45): the measured −3 dB point against $f_c$, and without pre-warping against the arctangent | 0.1 %; 0.1 % |
| `test_iir_butterworth_response` | the same filters at 500 frequencies: the gain against the formula | 10⁻⁹ |
| `test_iir_stable` | the 576 sections of orders 1 to 16: poles inside the unit circle | exact |
| `test_iir_runs` | orders 1 to 8, 40000 samples of a sine at the cutoff on a constant: the amplitude of the output against $1/\sqrt 2$, its mean against 1 | 10⁻⁹ |
| `test_iir_refusals` | bad orders, frequencies, sampling rates and lengths | exact |
| `test_window_sidelobes` | four windows of 1024 samples, 64 points per bin over 40 bins: the highest sidelobe against the transform of a long window and against Harris's table; the transform at the whole bins | 0.05 dB; 1 dB; 10⁻¹² |
| `test_window_fall_off` | the levels at 16.5 and 32.5 bins: the slope against −6, −18, −6, −18 dB per octave | 0.5 dB per octave |
| `test_window_widths` | the noise bandwidth against the closed form and the table; the 6 dB width against the transform of a long window | 10⁻¹²; 0.01 bin; 0.01 bin |
| `test_window_weak_tone` | a tone 60 dB below another, 20 bins away: its reading with the Hann and Blackman windows, and with the rectangular one | 10 %; more than 10 times too high |
| `test_window_resolution` | two equal tones 10 % closer and 10 % further apart than the 6 dB width, four windows: the reading half way between against 1 | above; below |
| `test_window_refusals` | empty windows, unknown kinds, windows of sum 0; the four samples of the shortest Hann window | exact |
| `test_am_lines` | $f_c = 2048$ Hz, $f_m = 40$ Hz, 8192 samples in 1 s, $m = 0.3, 0.8, 1$: the amplitude in every bin; the share of the side lines; the band with all but $10^{-9}$ of the power | 10⁻¹⁰; 10⁻¹⁰; exact |
| `test_fm_lines` | the same frequencies, $\beta = 0.1, 0.5, 1, 2.4048\ldots, 5, 10$: the amplitude in every bin against the Bessel integrals; the carrier at the zero of $J_0$ | 10⁻¹⁰; 10⁻¹⁰ |
| `test_fm_carson` | $\beta = 1, \dots, 20$: the 98 % band against that of the Bessel functions and against Carson's; the share inside Carson's band against the Bessel sum and 0.98 | exact; at most; 10⁻¹⁰; at least |
| `test_modulation_refusals` | signals that would alias, bad depths, indices, frequencies, lengths and shares | exact |
| `test_qam_constellation` | $M = 4, 16, 64, 256, 1024$: mean energy and least distance; the decision for every point moved by $0.499\,d$ on both carriers | 10⁻¹²; 10⁻¹²; exact |
| `test_qam_symbol_errors` | 4-, 16-, 64-QAM at five ratios $E_s/N_0$, $10^6$ symbols each, fixed seeds: the count of symbol errors against a binomial count with the rate $P_s$; the sum of the 15 squared deviations | 3.29 standard deviations (99.9 %); 37.7 (99.9 %) |
| `test_qam_gray_code` | all 140 pairs of neighbours differ in one bit; bit errors over symbol errors for 16-QAM at $d/2\sigma = 3$ | exact; 1.01 |
| `test_qam_refusals` | the same seed gives the same counts; unsupported sizes, symbols, ratios and lengths | exact |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/window.c#window_name` | the name of a window, for the figures |
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |

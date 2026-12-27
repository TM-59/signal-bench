# 4. Spectral analysis with windows

The spectrum of a finite record is not that of the signal: every tone appears as the transform of the window through which it was seen. Its sidelobes hide weak tones far away, its main lobe merges tones close by, and no window is best at both. The model evaluates four windows and compares their figures with the known ones. Every measured number quoted here is taken from the output of `make test` or from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S08 — Leakage: the sidelobes of the window

**Statement.** A tone of the amplitude $a$ at a distance of $\nu$ bins shows the amplitude $a\,\lvert W(\nu) \rvert$, with $W(\nu) = \sum_i w_i e^{-2\pi\mathrm{i}\nu i/n} / \sum_i w_i$. For the window $a_0 - a_1\cos(2\pi i/n) + a_2\cos(4\pi i/n)$ and a large $n$

$$\lvert W(\nu) \rvert = \frac{1}{a_0} \Big\lvert a_0 \operatorname{sinc}\nu + \sum_{k=1}^{2} \frac{a_k}{2}\big(\operatorname{sinc}(\nu - k) + \operatorname{sinc}(\nu + k)\big) \Big\rvert, \qquad \operatorname{sinc}\nu = \frac{\sin\pi\nu}{\pi\nu},$$

which is 0 at every whole $\nu$ beyond the main lobe and between them reaches

| Window | $a_0, a_1, a_2$ | main lobe ends at | highest sidelobe | fall-off |
|---|---|---|---|---|
| rectangular | 1, 0, 0 | 1 bin | −13.3 dB | −6 dB per octave |
| Hann | 0.5, 0.5, 0 | 2 bins | −31.5 dB | −18 dB per octave |
| Hamming | 0.54, 0.46, 0 | 2 bins | −42.7 dB | −6 dB per octave |
| Blackman | 0.42, 0.5, 0.08 | 3 bins | −58.1 dB | −18 dB per octave |

![Transforms of four windows](figures/window-transforms.svg)

*Figure: $20\log_{10}\lvert W(\nu) \rvert$ of the windows of 1024 samples from `window_response`.*

**Assumptions and where they break.** The signal is a sum of steady tones; one that starts or drifts within the record is spread by itself. The windows are periodic, $w_n = w_0$ being left out; the symmetric form used for filters (S04) has the zeros slightly off the bins. A tone exactly on a bin does not leak onto other bins under any of these windows, so a clean spectrum of a test tone says nothing about leakage.

**Derivation outline.** The record is the signal times the window, so its transform is the convolution of both. A cosine in the window shifts copies of the transform of the rectangular window by $\pm k$ bins. Far out, the sum falls as $1/\nu$ where the window jumps at its ends and as $1/\nu^3$ where only its second derivative does. See Harris, *Proceedings of the IEEE* 66 (1978) 51–83, table 1.

**Code.** `window_fill` in `src/window.c` writes the window, `window_response` evaluates $\lvert W \rvert$ at any $\nu$, and `windowed_amplitude` does the same for a record.

**Check.** `test_window_sidelobes`: with 1024 samples the largest $\lvert W \rvert$ on 64 points per bin over 40 bins beyond the main lobe is that of the formula within 0.05 dB and that of Harris's table, rounded there, within 1 dB; at the whole bins $\lvert W \rvert < 10^{-12}$. `test_window_fall_off`: from 16.5 to 32.5 bins the sidelobes fall by the table's rate within 0.5 dB per octave. `test_window_weak_tone`: a tone 60 dB below another, 20 bins away, both between bins, reads within 10 % of its amplitude with the Hann and Blackman windows, and more than ten times too much with the rectangular one. `test_window_refusals`: empty windows, unknown kinds and windows of sum 0 are refused. Measured: −13.264, −31.468, −42.674 and −58.109 dB, within 0.001 dB of the formula; −6.01, −18.09, −5.87 and −17.95 dB per octave; the weak tone reads 0.0172 instead of 0.0010 with the rectangular window.

## S09 — Resolution: the width of the main lobe

**Statement.** Two equal tones that are in phase in the middle of the record show less half way between them than one tone alone would when they are further apart than the 6 dB width of the window, the distance $\Delta$ with $\lvert W(\Delta/2) \rvert = \frac12$; about there the two peaks part. White noise reaches a bin as if through an ideal filter of the width

$$B = \frac{n \sum_i w_i^2}{\big(\sum_i w_i\big)^2} = \frac{a_0^2 + \frac12(a_1^2 + a_2^2)}{a_0^2} \text{ bins}.$$

| Window | 6 dB width | noise bandwidth $B$ |
|---|---|---|
| rectangular | 1.21 bins | 1.00 bins |
| Hann | 2.00 bins | 1.50 bins |
| Hamming | 1.81 bins | 1.36 bins |
| Blackman | 2.30 bins | 1.73 bins |

![Two tones two bins apart through three windows](figures/window-resolution.svg)

*Figure: two equal tones at the bins 199 and 201 from `windowed_amplitude`: two peaks with the rectangular window, one with the Blackman window, and with the Hann window, whose 6 dB width they are apart, a reading of 1 half way between with peaks only 2 % higher.*

**Assumptions and where they break.** The transform is a coherent sum, so with other phases the same tones may show a dip earlier or later; Harris gives the 6 dB width for the worst case of adding in phase. A longer record narrows all widths in hertz; zero padding only draws the same curve with more points.

**Derivation outline.** Half way between the tones both contribute $\lvert W(\Delta/2) \rvert$, together 1 at the 6 dB width, which is what one tone alone shows at its own frequency. The noise power in a bin is $\sum w_i^2$ times that of a sample, the power of a tone $(\sum w_i)^2$ times; Parseval's theorem gives the second form of $B$. Reference as in S08.

**Code.** `window_noise_bandwidth` and `windowed_amplitude` in `src/window.c`.

**Check.** `test_window_widths`: $B$ is the closed form within $10^{-12}$ and the value of Harris's table within 0.01 bin; the measured 6 dB width is that of the formula of S08 within 0.01 bin. The check was first written against 6 dB widths quoted from memory as those of Harris's table, 1.21, 2.00, 1.81 and 2.35 bins. The last disagrees with the formula, which gives 2.299 bins for these coefficients, and the table could not be consulted to settle where the 2.35 comes from; so the widths are now held to the formula, with the tolerance unchanged. `test_window_resolution`: for each window, tones 10 % further apart than the 6 dB width read less than 1 half way between them, tones 10 % closer more than 1. Measured: noise bandwidths 1.0000, 1.5000, 1.3628, 1.7268 and widths 1.2067, 2.0000, 1.8152, 2.2988 bins.

# 5. Amplitude and frequency modulation

A radio carrier takes a message along either in its size or in its frequency. The first needs a band twice as wide as the message; the second spreads it over as many lines as one is willing to pay for, and Carson's rule says how wide that is. The model modulates a carrier with a single tone, takes the spectrum with the FFT of S03 and compares every line with theory. Every measured number quoted here is taken from the output of `make test` or from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S10 — AM: two lines beside the carrier

**Statement.** The carrier $\cos 2\pi f_c t$ with the envelope $1 + m\cos 2\pi f_m t$ is

$$(1 + m\cos 2\pi f_m t)\cos 2\pi f_c t = \cos 2\pi f_c t + \frac m2 \cos 2\pi(f_c - f_m)t + \frac m2 \cos 2\pi(f_c + f_m)t .$$

Its spectrum has the carrier and one line on each side, it occupies $2f_m$, and the two side lines hold the share $m^2 / (2 + m^2)$ of the power: at most a third for $m \le 1$.

![Lines of an AM signal](figures/am-lines.svg)

*Figure: amplitudes $2\lvert X_k \rvert / n$ of an AM signal with $f_c = 2048$ Hz, $f_m = 40$ Hz, $m = 0.8$, from `am_signal` and `spectrum` of 8192 samples in one second, and the lines of the statement.*

**Assumptions and where they break.** The message is a single tone; for a message of the bandwidth $W$ each line becomes a sideband of that width. For $m > 1$ the envelope changes sign and an envelope detector no longer returns the message, though the spectrum still follows the formula.

**Derivation outline.** $\cos a \cos b = \frac12\cos(a - b) + \frac12\cos(a + b)$. See Haykin, *Communication Systems*, chapter on amplitude modulation, and Proakis and Salehi, *Communication Systems Engineering*, section 3.2.

**Code.** `am_signal` in `src/modulation.c`; `spectrum` in `src/sampling.c`.

**Check.** `test_am_lines`: for $m$ = 0.3, 0.8, 1 every bin of the spectrum is the amplitude of the statement, or 0 between the lines, to $10^{-10}$; so is the share of the side lines; the band that holds all but $10^{-9}$ of the power is $2f_m$. `test_modulation_refusals`: signals that would alias, bad depths, frequencies and lengths are refused. Measured: within $1.2 \times 10^{-16}$.

## S11 — FM: Bessel lines

**Statement.** With the frequency swinging by $\Delta f = \beta f_m$,

$$\cos(2\pi f_c t + \beta\sin 2\pi f_m t) = \sum_{k=-\infty}^{\infty} J_k(\beta) \cos 2\pi(f_c + k f_m)t .$$

The line at $f_c \pm k f_m$ has the amplitude $\lvert J_k(\beta) \rvert$, and the power is $\frac12$ whatever $\beta$ is. At $\beta = 2.4048$, the first zero of $J_0$, the carrier line vanishes.

![Lines of an FM signal](figures/fm-lines.svg)

*Figure: amplitudes of the lines of an FM signal with $f_c = 2048$ Hz, $f_m = 40$ Hz and $\beta = 5$ from `fm_signal` and `spectrum`, and $\lvert J_k(5) \rvert$.*

**Assumptions and where they break.** A single tone as the message; two tones give lines at all sums and differences, so FM is not linear. Lines beyond 0 and $f_s / 2$ would alias (S01); here they are below $10^{-12}$.

**Derivation outline.** $e^{\mathrm{i}\beta\sin\theta}$ has the Fourier coefficients $J_k(\beta) = \frac{1}{2\pi}\int_0^{2\pi} \cos(k\theta - \beta\sin\theta)\,\mathrm{d}\theta$; multiply by $e^{2\pi\mathrm{i} f_c t}$ and take the real part. The power follows from $\sum_k J_k^2 = 1$. References as in S10.

**Code.** `fm_signal` in `src/modulation.c`.

**Check.** `test_fm_lines`: for $\beta$ = 0.1, 0.5, 1, 2.4048…, 5, 10 every bin is $\lvert J_k(\beta) \rvert$, integrated in the test, or 0 between the lines, to $10^{-10}$; the carrier at the zero of $J_0$ is below $10^{-10}$. Measured: within $1.4 \times 10^{-15}$; the carrier is $1.1 \times 10^{-16}$.

## S12 — Carson's rule

**Statement.** The band

$$B = 2(\beta + 1)f_m = 2(\Delta f + f_m)$$

around the carrier holds at least 98 % of the power of an FM signal for $\beta = 1, 2, \dots, 20$; the narrowest band that does is $2Kf_m$ with $K$ the smallest number for which $J_0^2 + 2\sum_{k=1}^{K} J_k^2 \ge 0.98$.

![Occupied bandwidth against the modulation index](figures/fm-carson.svg)

*Figure: the band with 98 % of the power from `occupied_bandwidth`, over $f_m$ for $\beta = 0.25, 0.5, \dots, 10$ (dots), and Carson's rule (line). It grows in steps of $2f_m$, so between whole numbers some dots lie above the line.*

**Assumptions and where they break.** It is a rule of thumb: the share it holds sinks slowly as $\beta$ grows (0.9992 at $\beta = 1$, 0.987 at 20), and for a $\beta$ that is not a whole number the band ends between two lines, so it holds only the $\lfloor \beta \rfloor + 1$ lines on each side and may fall below 98 % (97.3 % at $\beta = 1.9$). For a message other than a tone the rule is used with the largest deviation and the highest message frequency.

**Derivation outline.** $J_k(\beta)$ falls faster than exponentially once $k$ exceeds $\beta$, so the lines beyond $k = \beta + 1$ add little; the share is the sum of $J_k^2$. See Carson, *Proceedings of the IRE* 10 (1922) 57–64, and Haykin, *Communication Systems*, chapter on angle modulation.

**Code.** `occupied_bandwidth` in `src/modulation.c` widens a band around the carrier bin by bin.

**Check.** `test_fm_carson`: for $\beta = 1, \dots, 20$ the measured 98 % band is $2Kf_m$ exactly and at most Carson's; the share of the power inside Carson's band is that of the Bessel functions to $10^{-10}$ and at least 0.98. Measured: the two bands are equal for all 20, and Carson's holds 0.99922 ($\beta = 1$) to 0.98693 ($\beta = 20$) of the power.

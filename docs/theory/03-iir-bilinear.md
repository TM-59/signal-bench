# 3. IIR filters by the bilinear transform

A filter that feeds its output back reaches a steep edge with a handful of coefficients, where a windowed FIR filter needs hundreds. The classical route takes a design from analog electronics and moves it to the sampled world by a substitution that keeps it stable but bends the frequency axis. The model designs Butterworth low-pass filters this way and measures where their −3 dB point falls. Every measured number quoted here is taken from the output of `make test` or from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S06 — The bilinear transform of the Butterworth low-pass

**Statement.** The Butterworth low-pass of the order $N$ has $\lvert H_a(\mathrm{i}\Omega) \rvert^2 = 1 / \big(1 + (\Omega/\Omega_c)^{2N}\big)$ with its $N$ poles on the left half of the circle of radius $\Omega_c$. The substitution

$$s = 2 f_s\, \frac{1 - z^{-1}}{1 + z^{-1}}$$

turns it into a stable recursive filter with

$$\lvert H(f) \rvert^2 = \frac{1}{1 + \left(\dfrac{\tan(\pi f / f_s)}{\tan(\pi f_c / f_s)}\right)^{2N}}, \qquad 0 \le f < \frac{f_s}{2},$$

where $\Omega_c = 2 f_s \tan(\pi f_c / f_s)$. It is 1 at $f = 0$, falls without ripple and is 0 at $f_s / 2$.

![Butterworth filters of the orders 1, 2, 4 and 8](figures/iir-orders.svg)

*Figure: $20 \log_{10} \lvert H \rvert$ for $f_s = 48$ kHz and $f_c = 4.8$ kHz from `iir_gain`: every order passes through −3 dB at the cutoff.*

**Assumptions and where they break.** The arithmetic is exact enough: run as one recursion of order $N$, a filter with a low cutoff loses its poles to rounding, so it is run as sections of order two, whose poles stay put; the check goes down to $f_c = f_s / 1000$. The phase is not linear, unlike that of the filters of S04.

**Derivation outline.** On the unit circle $z = e^{2\pi\mathrm{i} f / f_s}$ the substitution gives $s = 2\mathrm{i} f_s \tan(\pi f / f_s)$, which put into $H_a$ is the formula. $\lvert z \rvert < 1$ exactly when $\operatorname{Re} s < 0$, so stable poles stay stable. A pair of poles at the angles $\pm\varphi$ from the negative axis gives $s^2 + 2\cos\varphi\,\Omega_c s + \Omega_c^2$, and with $K = \Omega_c / 2f_s$ the section $b_0 = b_2 = K^2/D$, $b_1 = 2b_0$, $a_1 = 2(K^2 - 1)/D$, $a_2 = (1 - 2K\cos\varphi + K^2)/D$, $D = 1 + 2K\cos\varphi + K^2$. See Oppenheim and Schafer, *Discrete-Time Signal Processing* (3rd edition), sections 7.2 and 7.3, and Butterworth, *Wireless Engineer* 7 (1930) 536–541.

**Code.** `butterworth_lowpass` in `src/iir.c` returns the sections, `iir_gain` multiplies their gains, and `iir_filter` runs them over a signal.

**Check.** `test_iir_butterworth_response`: orders 1 to 10 and $f_c / f_s$ = 0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.45, at 500 frequencies from 0 to $f_s / 2$: the gain is the formula to $1 \times 10^{-9}$. `test_iir_stable`: the 576 sections of the orders 1 to 16 satisfy $\lvert a_2 \rvert < 1$ and $\lvert a_1 \rvert < 1 + a_2$. `test_iir_runs`: for orders 1 to 8, a sine at the cutoff on a constant 1 leaves `iir_filter` with the amplitude $1/\sqrt 2$ on a constant 1, to $1 \times 10^{-9}$. `test_iir_refusals`: bad orders, frequencies and lengths are refused. Measured: gain within $1.1 \times 10^{-11}$; amplitude and mean within $1.0 \times 10^{-14}$.

## S07 — Pre-warping puts the −3 dB point where it was asked for

**Statement.** The transform moves the analog frequency $F$ to

$$f = \frac{f_s}{\pi} \arctan\frac{\pi F}{f_s} < F .$$

A design for the analog cutoff $F = f_c$ therefore has its −3 dB point too low; a design for the pre-warped cutoff $F = (f_s / \pi) \tan(\pi f_c / f_s)$ has it at $f_c$ exactly, for every order.

![The −3 dB point with and without pre-warping](figures/iir-warping.svg)

*Figure: the −3 dB point of filters of order 4, measured by bisection on `iir_gain`, against the frequency asked for, with and without pre-warping (dots), and the arctangent (line).*

**Assumptions and where they break.** One frequency can be put right; all others stay bent, so a design with several edges pre-warps each of them, and a filter whose phase matters over a band cannot be moved this way at all. Well below $f_s$ the bending is small: 0.3 % at $f_c = 0.03 f_s$.

**Derivation outline.** From S06, $2\pi F = 2 f_s \tan(\pi f / f_s)$; solve for $f$. The Butterworth gain is $1/\sqrt2$ at $\Omega_c$ for every order. References as in S06.

**Code.** `butterworth_lowpass` in `src/iir.c`; its argument `prewarp` chooses between the two designs.

**Check.** `test_iir_half_power_point`: for the 80 filters of S06 the frequency at which the gain is $1/\sqrt2$, found by bisection, is $f_c$ within 0.1 %, and without pre-warping it is the arctangent within 0.1 %. Measured: $4.9 \times 10^{-14}$ and $2.7 \times 10^{-14}$. Without pre-warping the filter for 21 kHz at 48 kHz falls to −3 dB at 14.4 kHz.

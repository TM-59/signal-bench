# 2. FIR filter design by windowing

An ideal low-pass filter has an impulse response that never ends. Cutting it off after $M + 1$ samples gives a filter that can be run, but the cut leaves a ripple beside the edge that no longer filter removes; fading the ends out with a window trades that ripple for a wider transition. The model designs such filters and measures both quantities against the limit of a long filter and against the tables of the textbooks. Every measured number quoted here is taken from the output of `make test` or from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S04 — The ripple depends on the window, not on the length

**Statement.** The low-pass with the cutoff $f_c$ (cycles per sample) and the even order $M$ is

$$h_i = w_i\, \frac{\sin\big(2\pi f_c (i - M/2)\big)}{\pi (i - M/2)}, \qquad i = 0, \dots, M,$$

with a window $w$ that is symmetric about $M/2$. Its frequency response is a delay of $M/2$ samples times the real amplitude $A(f) = \sum_i h_i \cos 2\pi f (i - M/2)$. For the window $a_0 + a_1\cos 2\pi t + a_2 \cos 4\pi t$, $t = (i - M/2)/M$, and a large $M$ the amplitude at the distance $u / M$ above the cutoff tends to

$$G(u) = \frac12 - \frac1\pi\Big[a_0 \operatorname{Si}(\pi u) + \sum_{k=1}^{2} \frac{a_k}{2}\big(\operatorname{Si}(\pi(u - k)) + \operatorname{Si}(\pi(u + k))\big)\Big], \qquad \operatorname{Si}(x) = \int_0^x \frac{\sin s}{s}\,\mathrm{d}s,$$

which does not contain $M$. The largest error $\delta$ is therefore a property of the window and is the same in the passband ($1 \pm \delta$) and in the stopband ($\pm\delta$):

| Window | $\delta$ | $-20\log_{10}\delta$ | textbook table |
|---|---|---|---|
| rectangular | 0.0895 | 20.96 dB | 21 dB |
| Hann | 0.00635 | 43.94 dB | 44 dB |
| Hamming | 0.00196 | 54.17 dB | 53 dB |
| Blackman | 0.000172 | 75.29 dB | 74 dB |

![Amplitude of four windowed-sinc filters](figures/fir-response.svg)

*Figure: $20\log_{10}\lvert A \rvert$ of the filters of order 100 with $f_c = 0.25$ from `fir_lowpass` and `fir_amplitude`.*

**Assumptions and where they break.** The two edges at $\pm f_c$, and their images at $1 \pm f_c$, must be many transition widths apart; the ripple of the far edge adds up to about $w_0 / (\pi^2 \cdot 2 f_c M)$, $w_0$ the value of the window at its ends, which matters for short filters with a rectangular or Hamming window. The error is the largest beside the edge and the design cannot place it elsewhere: an equiripple design (Parks and McClellan) needs fewer coefficients for the same $\delta$, and has separate errors for the two bands.

**Derivation outline.** Multiplying by $w$ convolves the ideal response, a rectangle, with the transform $W$ of the window, so near one edge $A$ is the running integral of $W$. With $\nu$ the frequency times $M$, $W(\nu) = a_0 \operatorname{sinc}\nu + \sum_k \frac{a_k}{2}\big(\operatorname{sinc}(\nu - k) + \operatorname{sinc}(\nu + k)\big)$, and $\int_0^u \operatorname{sinc} = \operatorname{Si}(\pi u)/\pi$. For the rectangular window this is the Gibbs phenomenon, $\delta = \operatorname{Si}(\pi)/\pi - \frac12$. See Oppenheim and Schafer, *Discrete-Time Signal Processing* (3rd edition), section 7.5 and table 7.2, and Ifeachor and Jervis, *Digital Signal Processing*, table 7.3.

**Code.** `fir_lowpass` in `src/fir.c` fills $h$ with the window of `window_fill` in `src/window.c`; `fir_amplitude` sums $A(f)$.

**Check.** The edges of the bands are the points $f_c \pm u_\delta / M$ of S05. `test_fir_meets_specification`: for four windows, $M = 100, 200, 400$ and $f_c = 0.2, 0.25, 0.3$ (36 filters) the largest deviation in both bands, on 64 points per $1/M$, is below the attenuation of the table, less 0.5 dB for its rounding to whole decibels. `test_fir_ripple_limit`: for $M = 400$, $f_c = 0.25$ the deviations of both bands are $\delta$ of the limit within 0.5 dB, $\operatorname{Si}$ integrated by Simpson's rule in the test. `test_fir_symmetry_and_refusals`: $h$ is symmetric to the last bit; bad orders, cutoffs and windows are refused. Measured: least attenuation 20.86, 43.94, 53.86 and 75.27 dB; for $M = 400$ both bands within 0.003 dB of the limit.

## S05 — The transition is as wide as the window allows, and shrinks as 1/M

**Statement.** With $u_\delta$ the distance at which $G$ first falls to $\delta$, the amplitude goes from $1 - \delta$ to $\delta$ over the width $\Delta f = 2u_\delta / M$, centred on $f_c$, where $A = \frac12$ (−6 dB):

| Window | $2u_\delta$ | textbook table |
|---|---|---|
| rectangular | 0.922 | 0.9 |
| Hann | 3.124 | 3.1 |
| Hamming | 3.330 | 3.3 |
| Blackman | 5.587 | 5.5 |

The order for a wanted width follows: $M = 2u_\delta / \Delta f$.

![Amplitude beside the cutoff for three orders](figures/fir-edge.svg)

*Figure: $A(f)$ beside $f_c = 0.25$ with the rectangular window for the orders 40, 80 and 160: the transition narrows, the overshoot of 9 % stays.*

**Assumptions and where they break.** Those of S04. The cutoff of the design is the −6 dB point, not the −3 dB point and not the end of the passband; a specification that names the end of the passband has to move $f_c$ up by half the transition.

**Derivation outline.** $G$ depends on $u = (f - f_c)M$ only, so any feature of it lies at a distance proportional to $1/M$; $G(-u) = 1 - G(u)$ makes the two halves equal and $G(0) = \frac12$. References as in S04.

**Code.** `fir_lowpass` and `fir_amplitude` in `src/fir.c`.

**Check.** `test_fir_transition_width`: for $M = 400$ the measured width times $M$ is $2u_\delta$ within 1 % and the table's value within 0.15; $A(f_c) = \frac12$ within 0.003 for $M = 100, 200, 400$. Measured: 0.9219, 3.1240, 3.3297 and 5.5869, within $7.4 \times 10^{-6}$ (relative) of the limit and at most 0.087 from the table; $A(f_c) = \frac12$ to rounding, which the symmetry of $f_c = \frac14$ makes exact.

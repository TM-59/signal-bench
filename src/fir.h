/* Linear-phase FIR low-pass filters designed by windowing. */
#ifndef FIR_H
#define FIR_H

#include "window.h"

/* The windowed-sinc low-pass of the even order m (m + 1 coefficients):
 * h[i] = w[i] sin(2 pi fc (i - m / 2)) / (pi (i - m / 2)), fc the cutoff in cycles per sample.
 * Returns 0, or -1 when m < 2, m is odd, fc is outside (0, 1/2) or the window is unknown. */
int fir_lowpass(WindowKind kind, int m, double fc, double *h);

/* The amplitude A(f) = sum_i h[i] cos(2 pi f (i - (n - 1) / 2)) of a symmetric filter with n
 * coefficients at f cycles per sample; the frequency response is A(f) times a pure delay of
 * (n - 1) / 2 samples. NaN for bad arguments. */
double fir_amplitude(const double *h, int n, double f);

#endif

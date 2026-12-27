/* Recursive (IIR) low-pass filters by the bilinear transform. */
#ifndef IIR_H
#define IIR_H

enum { IIR_ORDER_MAX = 16, IIR_SECTIONS_MAX = 8 };

/* y[i] = b0 x[i] + b1 x[i-1] + b2 x[i-2] - a1 y[i-1] - a2 y[i-2]. */
typedef struct {
    double b0, b1, b2, a1, a2;
} Biquad;

/* The Butterworth low-pass of the given order (1 .. IIR_ORDER_MAX) with the cutoff fc sampled at
 * fs, 0 < fc < fs / 2, as (order + 1) / 2 sections. With prewarp the analog filter is designed for
 * the frequency tan(pi fc / fs) fs / pi, which the bilinear transform moves to fc; without it for
 * fc itself. Returns the number of sections, or -1 for bad arguments. */
int butterworth_lowpass(int order, double fc, double fs, int prewarp, Biquad *s);

/* |H| of count sections in series at the frequency f sampled at fs. NaN for bad arguments. */
double iir_gain(const Biquad *s, int count, double f, double fs);

/* Run count sections in series over x[0 .. n - 1] from rest; y may be x. Returns 0 or -1. */
int iir_filter(const Biquad *s, int count, const double *x, int n, double *y);

#endif

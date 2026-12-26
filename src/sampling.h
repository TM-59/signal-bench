/* Sampling of tones, aliasing and the spectrum used to measure it. */
#ifndef SAMPLING_H
#define SAMPLING_H

/* The frequency at which a tone of frequency f >= 0 appears after sampling at fs > 0:
 * |f - k fs| with k the integer nearest f / fs, in [0, fs / 2]. NaN for bad arguments. */
double alias_frequency(double f, double fs);

/* x[i] = cos(2 pi f i / fs + phase), i = 0 .. n - 1. Returns 0, or -1 when n < 1, fs <= 0, f < 0
 * or an argument is not finite. */
int sample_tone(double f, double fs, double phase, int n, double *x);

/* mag[k] = |X_k|, k = 0 .. n / 2, the magnitudes of the DFT X_k = sum_i x_i e^(-2 pi i k i / n) of
 * x[0 .. n - 1], by a radix-2 FFT. Returns 0, or -1 when n < 2 or n is not a power of two. */
int spectrum(const double *x, int n, double *mag);

/* The frequency of the spectral peak of x[0 .. n - 1] sampled at fs: Hann window, largest bin in
 * 0 .. n / 2, refined by a parabola through the log magnitudes of that bin and its neighbours.
 * NaN when n < 4, n is not a power of two, fs <= 0 or the signal is zero. */
double peak_frequency(const double *x, int n, double fs);

#endif

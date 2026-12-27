/* Amplitude and frequency modulation of a carrier by a single tone. */
#ifndef MODULATION_H
#define MODULATION_H

/* x[i] = (1 + depth cos(2 pi fm t)) cos(2 pi fc t), t = i / fs, i = 0 .. n - 1. Returns 0, or -1
 * when n < 1, fs <= 0, fm <= 0, fc + fm >= fs / 2, fc <= fm, depth < 0 or a value is not finite. */
int am_signal(double fc, double fm, double depth, double fs, int n, double *x);

/* x[i] = cos(2 pi fc t + beta sin(2 pi fm t)): the instantaneous frequency is
 * fc + beta fm cos(2 pi fm t). Returns 0, or -1 as am_signal, for a negative beta. */
int fm_signal(double fc, double fm, double beta, double fs, int n, double *x);

/* The width of the narrowest band around bin centre, in bins and counted between its outermost
 * bins, that holds at least the given fraction (0 .. 1) of the power of the spectrum mag[0 .. bins],
 * mag[k] = |X_k| of a real signal of 2 bins samples. -1 for bad arguments. */
int occupied_bandwidth(const double *mag, int bins, int centre, double fraction);

#endif

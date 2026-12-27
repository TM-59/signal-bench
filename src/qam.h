/* Square quadrature amplitude modulation (QAM) over a channel with white Gaussian noise. */
#ifndef QAM_H
#define QAM_H

/* The point (*i, *q) of symbol 0 .. m - 1 of the square constellation with m = 4, 16, 64, 256 or
 * 1024 points and the mean energy i^2 + q^2 = 1. Neighbouring points differ in one bit (Gray code).
 * Returns 0, or -1 for bad arguments. */
int qam_point(int m, int symbol, double *i, double *q);

/* The symbol whose point is nearest to (i, q), or -1 for bad arguments. */
int qam_decide(int m, double i, double q);

typedef struct {
    long symbols;       /* symbols sent */
    long symbol_errors; /* decided wrongly */
    long bit_errors;    /* wrong bits among symbols log2(m) */
} QamCount;

/* Send symbols random symbols at the ratio esn0 = Es / N0 (not in dB): each of i and q gets
 * Gaussian noise of the variance 1 / (2 esn0). The same seed gives the same run. Returns 0, or -1
 * when m is not supported, esn0 <= 0 or not finite, or symbols < 1. */
int qam_simulate(int m, double esn0, long symbols, unsigned long long seed, QamCount *count);

#endif

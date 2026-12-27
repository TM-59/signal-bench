/* Cosine-sum windows, shared by the filter design and the spectral analysis. */
#ifndef WINDOW_H
#define WINDOW_H

typedef enum {
    WINDOW_RECTANGULAR,
    WINDOW_HANN,
    WINDOW_HAMMING,
    WINDOW_BLACKMAN,
    WINDOW_KINDS
} WindowKind;

/* w[i] = a0 - a1 cos(2 pi i / p) + a2 cos(4 pi i / p), i = 0 .. n - 1, with p = n for a periodic
 * window (spectral analysis) and p = n - 1 for a symmetric one (filter design). Returns 0, or -1
 * when the kind is unknown, n < 1, or n < 2 for a symmetric window. */
int window_fill(WindowKind kind, int n, int periodic, double *w);

/* "rectangular", "Hann", "Hamming" or "Blackman"; NULL for an unknown kind. */
const char *window_name(WindowKind kind);

/* |sum_i w[i] exp(-2 pi i nu i / n)| / sum_i w[i]: the transform of the window at the distance nu
 * (in bins of 1 / n) from a tone, 1 at nu = 0. NaN for bad arguments or a window of sum 0. */
double window_response(const double *w, int n, double nu);

/* The equivalent noise bandwidth n sum w^2 / (sum w)^2 in bins. NaN as above. */
double window_noise_bandwidth(const double *w, int n);

/* The amplitude of the tone at the frequency nu (in bins, any real number) that the windowed
 * samples x[0 .. n - 1] show: 2 |sum_i w[i] x[i] exp(-2 pi i nu i / n)| / sum_i w[i]. NaN as above. */
double windowed_amplitude(const double *x, const double *w, int n, double nu);

#endif

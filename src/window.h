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

#endif

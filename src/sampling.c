/* Sampling of tones, aliasing and the spectrum. */
#include "sampling.h"

#include <math.h>
#include <stdlib.h>

static const double PI = 3.14159265358979323846;

double alias_frequency(double f, double fs)
{
    if (!isfinite(f) || !isfinite(fs) || f < 0 || fs <= 0) {
        return NAN;
    }
    return fabs(f - round(f / fs) * fs);
}

int sample_tone(double f, double fs, double phase, int n, double *x)
{
    if (n < 1 || !x || !isfinite(f) || !isfinite(fs) || !isfinite(phase) || f < 0 || fs <= 0) {
        return -1;
    }
    for (int i = 0; i < n; i++) {
        /* f i modulo fs keeps the argument below 2 pi and its rounding small; whole turns drop. */
        double r = fmod(f * i, fs);
        x[i] = cos(2 * PI * r / fs + phase);
    }
    return 0;
}

static int power_of_two(int n)
{
    return n >= 2 && (n & (n - 1)) == 0;
}

/* In-place radix-2 decimation-in-time FFT of re + i im, n a power of two. */
static void fft(double *re, double *im, int n)
{
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) {
            j ^= bit;
        }
        j ^= bit;
        if (i < j) {
            double t = re[i];
            re[i] = re[j];
            re[j] = t;
            t = im[i];
            im[i] = im[j];
            im[j] = t;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        int half = len / 2;
        for (int k = 0; k < half; k++) {
            /* Each twiddle factor directly from cos and sin, not by recurrence. */
            double wr = cos(2 * PI * k / len), wi = -sin(2 * PI * k / len);
            for (int s = 0; s < n; s += len) {
                int a = s + k, b = a + half;
                double tr = wr * re[b] - wi * im[b], ti = wr * im[b] + wi * re[b];
                re[b] = re[a] - tr;
                im[b] = im[a] - ti;
                re[a] += tr;
                im[a] += ti;
            }
        }
    }
}

/* |X_k| for k = 0 .. n / 2 of x times the window w (all ones when w is NULL). */
static int magnitudes(const double *x, const double *w, int n, double *mag)
{
    if (!power_of_two(n) || !x || !mag) {
        return -1;
    }
    double *re = malloc(2 * (size_t)n * sizeof *re);
    if (!re) {
        return -1;
    }
    double *im = re + n;
    for (int i = 0; i < n; i++) {
        re[i] = w ? x[i] * w[i] : x[i];
        im[i] = 0;
    }
    fft(re, im, n);
    for (int k = 0; k <= n / 2; k++) {
        mag[k] = hypot(re[k], im[k]);
    }
    free(re);
    return 0;
}

int spectrum(const double *x, int n, double *mag)
{
    return magnitudes(x, NULL, n, mag);
}

double peak_frequency(const double *x, int n, double fs)
{
    if (n < 4 || !power_of_two(n) || !isfinite(fs) || fs <= 0 || !x) {
        return NAN;
    }
    double *w = malloc(((size_t)n + (size_t)n / 2 + 1) * sizeof *w);
    if (!w) {
        return NAN;
    }
    double *mag = w + n;
    for (int i = 0; i < n; i++) {
        w[i] = 0.5 * (1 - cos(2 * PI * i / n));
    }
    double result = NAN;
    if (magnitudes(x, w, n, mag) == 0) {
        int m = 0;
        for (int k = 1; k <= n / 2; k++) {
            m = mag[k] > mag[m] ? k : m;
        }
        if (mag[m] > 0) {
            /* At bin 0 and bin n / 2 the mirror bin stands in for the missing neighbour. */
            double lo = mag[m > 0 ? m - 1 : 1], hi = mag[m < n / 2 ? m + 1 : n / 2 - 1];
            double a = log(lo), b = log(mag[m]), c = log(hi);
            double den = a - 2 * b + c, delta = 0;
            if (lo > 0 && hi > 0 && den < 0) {
                delta = 0.5 * (a - c) / den;
            }
            result = (m + delta) * fs / n;
        }
    }
    free(w);
    return result;
}

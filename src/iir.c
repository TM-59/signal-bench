/* Recursive (IIR) low-pass filters by the bilinear transform. */
#include "iir.h"

#include <complex.h>
#include <math.h>

static const double PI = 3.14159265358979323846;

int butterworth_lowpass(int order, double fc, double fs, int prewarp, Biquad *s)
{
    if (order < 1 || order > IIR_ORDER_MAX || !s || !isfinite(fs) || !(fc > 0 && fc < fs / 2)) {
        return -1;
    }
    /* The analog cutoff over 2 fs. */
    const double k = prewarp ? tan(PI * fc / fs) : PI * fc / fs;
    int count = 0;
    if (order % 2) {
        double d = 1 + k;
        s[count++] = (Biquad){k / d, k / d, 0, (k - 1) / d, 0};
    }
    for (int i = 0; i < order / 2; i++) {
        /* The poles lie at the angles +-phi from the negative real axis. */
        double phi = order % 2 ? PI * (i + 1) / order : PI * (2 * i + 1) / (2 * order);
        double damping = 2 * k * cos(phi), d = 1 + damping + k * k;
        s[count++] = (Biquad){k * k / d, 2 * k * k / d, k * k / d, 2 * (k * k - 1) / d,
                              (1 - damping + k * k) / d};
    }
    return count;
}

double iir_gain(const Biquad *s, int count, double f, double fs)
{
    if (!s || count < 1 || !isfinite(f) || !isfinite(fs) || fs <= 0) {
        return NAN;
    }
    double complex z = cexp(-2 * PI * I * f / fs), h = 1; /* the delay of one sample */
    for (int i = 0; i < count; i++) {
        h *= (s[i].b0 + z * (s[i].b1 + z * s[i].b2)) / (1 + z * (s[i].a1 + z * s[i].a2));
    }
    return cabs(h);
}

int iir_filter(const Biquad *s, int count, const double *x, int n, double *y)
{
    if (!s || count < 1 || !x || n < 1 || !y) {
        return -1;
    }
    for (int c = 0; c < count; c++) {
        /* Transposed direct form II. */
        double u = 0, v = 0;
        for (int i = 0; i < n; i++) {
            double in = c == 0 ? x[i] : y[i], out = s[c].b0 * in + u;
            u = s[c].b1 * in - s[c].a1 * out + v;
            v = s[c].b2 * in - s[c].a2 * out;
            y[i] = out;
        }
    }
    return 0;
}

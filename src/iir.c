/* Recursive (IIR) low-pass filters by the bilinear transform. */
#include "iir.h"

int butterworth_lowpass(int order, double fc, double fs, int prewarp, Biquad *s)
{
    (void)order, (void)fc, (void)fs, (void)prewarp, (void)s;
    return -1;
}

double iir_gain(const Biquad *s, int count, double f, double fs)
{
    (void)s, (void)count, (void)f;
    return 0 * fs;
}

int iir_filter(const Biquad *s, int count, const double *x, int n, double *y)
{
    (void)s, (void)count, (void)x, (void)n, (void)y;
    return -1;
}

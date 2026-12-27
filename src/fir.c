/* Linear-phase FIR low-pass filters designed by windowing. */
#include "fir.h"

int fir_lowpass(WindowKind kind, int m, double fc, double *h)
{
    (void)kind, (void)m, (void)fc, (void)h;
    return -1;
}

double fir_amplitude(const double *h, int n, double f)
{
    (void)h, (void)n;
    return 0 * f;
}

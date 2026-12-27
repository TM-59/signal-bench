/* Linear-phase FIR low-pass filters designed by windowing. */
#include "fir.h"

#include <math.h>

static const double PI = 3.14159265358979323846;

int fir_lowpass(WindowKind kind, int m, double fc, double *h)
{
    if (m < 2 || m % 2 != 0 || !(fc > 0 && fc < 0.5) || window_fill(kind, m + 1, 0, h) != 0) {
        return -1;
    }
    for (int i = 0; i <= m / 2; i++) {
        int d = m / 2 - i;
        h[i] *= d == 0 ? 2 * fc : sin(2 * PI * fc * d) / (PI * d);
        h[m - i] = h[i];
    }
    return 0;
}

double fir_amplitude(const double *h, int n, double f)
{
    if (!h || n < 1 || !isfinite(f)) {
        return NAN;
    }
    double sum = 0;
    for (int i = 0; i < n; i++) {
        sum += h[i] * cos(2 * PI * f * (i - 0.5 * (n - 1)));
    }
    return sum;
}

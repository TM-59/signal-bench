/* Amplitude and frequency modulation of a carrier by a single tone. */
#include "modulation.h"

#include <math.h>

static const double PI = 3.14159265358979323846;

static int valid(double fc, double fm, double fs, int n, const double *x)
{
    return x && n >= 1 && isfinite(fc) && isfinite(fs) && fm > 0 && fc > fm && fc + fm < fs / 2;
}

/* 2 pi f i / fs, reduced to one turn. */
static double angle(double f, int i, double fs)
{
    return 2 * PI * fmod(f * i, fs) / fs;
}

int am_signal(double fc, double fm, double depth, double fs, int n, double *x)
{
    if (!valid(fc, fm, fs, n, x) || !isfinite(depth) || depth < 0) {
        return -1;
    }
    for (int i = 0; i < n; i++) {
        x[i] = (1 + depth * cos(angle(fm, i, fs))) * cos(angle(fc, i, fs));
    }
    return 0;
}

int fm_signal(double fc, double fm, double beta, double fs, int n, double *x)
{
    if (!valid(fc, fm, fs, n, x) || !isfinite(beta) || beta < 0) {
        return -1;
    }
    for (int i = 0; i < n; i++) {
        x[i] = cos(angle(fc, i, fs) + beta * sin(angle(fm, i, fs)));
    }
    return 0;
}

int occupied_bandwidth(const double *mag, int bins, int centre, double fraction)
{
    if (!mag || bins < 1 || centre < 0 || centre > bins || !(fraction >= 0 && fraction <= 1)) {
        return -1;
    }
    /* Bins 0 and bins have no mirror image, so they count half as much as the others. */
    double total = 0;
    for (int k = 0; k <= bins; k++) {
        total += (k == 0 || k == bins ? 0.5 : 1) * mag[k] * mag[k];
    }
    double held = 0;
    for (int d = 0; d <= bins; d++) {
        int side[2] = {centre - d, centre + d};
        for (int j = 0; j < (d ? 2 : 1); j++) {
            int k = side[j];
            if (k >= 0 && k <= bins) {
                held += (k == 0 || k == bins ? 0.5 : 1) * mag[k] * mag[k];
            }
        }
        if (held >= fraction * total) {
            return 2 * d;
        }
    }
    return 2 * bins; /* only rounding in the sum can bring us here */
}

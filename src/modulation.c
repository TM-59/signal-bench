/* Amplitude and frequency modulation of a carrier by a single tone. */
#include "modulation.h"

int am_signal(double fc, double fm, double depth, double fs, int n, double *x)
{
    (void)fc, (void)fm, (void)depth, (void)fs, (void)n, (void)x;
    return -1;
}

int fm_signal(double fc, double fm, double beta, double fs, int n, double *x)
{
    (void)fc, (void)fm, (void)beta, (void)fs, (void)n, (void)x;
    return -1;
}

int occupied_bandwidth(const double *mag, int bins, int centre, double fraction)
{
    (void)mag, (void)bins, (void)centre, (void)fraction;
    return -1;
}

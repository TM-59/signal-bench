/* Sampling of tones, aliasing and the spectrum. */
#include "sampling.h"

#include <math.h>

double alias_frequency(double f, double fs)
{
    (void)f;
    (void)fs;
    return NAN;
}

int sample_tone(double f, double fs, double phase, int n, double *x)
{
    (void)f;
    (void)fs;
    (void)phase;
    (void)n;
    (void)x;
    return -1;
}

int spectrum(const double *x, int n, double *mag)
{
    (void)x;
    (void)n;
    (void)mag;
    return -1;
}

double peak_frequency(const double *x, int n, double fs)
{
    (void)x;
    (void)n;
    (void)fs;
    return NAN;
}

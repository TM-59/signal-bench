/* The edge of a windowed-sinc low-pass in the limit of a long filter, written out for the tests
 * independently of src/. With the window a0 + a1 cos(2 pi t) + a2 cos(4 pi t), |t| <= 1/2, the
 * amplitude at the distance u / m from the cutoff is
 *   G(u) = 1/2 - (a0 Si(pi u) + sum_k a_k / 2 (Si(pi (u - k)) + Si(pi (u + k)))) / pi. */
#ifndef EDGE_H
#define EDGE_H

#include <math.h>

static const double EDGE_PI = 3.14159265358979323846;
static const double EDGE_WINDOWS[4][3] = {
    {1, 0, 0}, {0.5, 0.5, 0}, {0.54, 0.46, 0}, {0.42, 0.5, 0.08}};

/* The sine integral by Simpson's rule on 2000 intervals; the step stays below 0.02. */
static inline double sine_integral(double x)
{
    enum { N = 2000 };
    double h = x / N, sum = 1 + (x == 0 ? 1 : sin(x) / x);
    for (int i = 1; i < N; i++) {
        sum += (i % 2 ? 4 : 2) * sin(i * h) / (i * h == 0 ? 1 : i * h);
    }
    return x == 0 ? 0 : sum * h / 3;
}

static inline double edge_amplitude(int window, double u)
{
    const double *a = EDGE_WINDOWS[window];
    double s = a[0] * sine_integral(EDGE_PI * u);
    for (int k = 1; k <= 2; k++) {
        s += a[k] / 2 * (sine_integral(EDGE_PI * (u - k)) + sine_integral(EDGE_PI * (u + k)));
    }
    return 0.5 - s / EDGE_PI;
}

/* The largest ripple delta beside the edge and the distance u at which G first falls to it. */
static inline void edge_limits(int window, double *delta, double *u)
{
    *delta = 0;
    for (int i = 1; i <= 800; i++) {
        *delta = fmax(*delta, -edge_amplitude(window, 0.01 * i));
    }
    double lo = 0, hi = 0;
    while (edge_amplitude(window, hi) > *delta) {
        lo = hi;
        hi += 0.05;
    }
    for (int i = 0; i < 40; i++) {
        double mid = 0.5 * (lo + hi);
        *(edge_amplitude(window, mid) > *delta ? &lo : &hi) = mid;
    }
    *u = hi;
}

#endif

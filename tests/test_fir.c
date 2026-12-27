/* Windowed-sinc low-pass filters against the specifications of their windows (S04 and S05 of
 * docs/theory/02-fir-windowing.md). */
#include "../src/fir.h"
#include "check.h"
#include "edge.h"

#include <math.h>

enum { MMAX = 400, PER = 64 };

/* Stopband attenuation in dB (Oppenheim and Schafer, table 7.2) and transition width times the
 * order (Ifeachor and Jervis, table 7.3), rounded there. */
static const double ATTENUATION[4] = {21, 44, 53, 74}, WIDTH[4] = {0.9, 3.1, 3.3, 5.5};

static double h[MMAX + 1];

/* The largest |A - 1| up to fc - u / m and the largest |A| from fc + u / m, PER points per 1 / m. */
static void deviations(int m, double fc, double u, double *pass, double *stop)
{
    *pass = *stop = 0;
    for (int i = 0; i <= m * PER / 2; i++) {
        double f = (double)i / (m * PER), a = fir_amplitude(h, m + 1, f);
        if (f <= fc - u / m) {
            *pass = worse(*pass, fabs(a - 1));
        } else if (f >= fc + u / m) {
            *stop = worse(*stop, fabs(a));
        }
    }
}

/* The distance from fc, times m, at which the amplitude first reaches level on the given side. */
static double reach(int m, double fc, double level, int side)
{
    double lo = 0, hi = 0;
    while (hi < 8 && side * (fir_amplitude(h, m + 1, fc + side * hi / m) - level) > 0) {
        lo = hi;
        hi += 0.01;
    }
    for (int i = 0; i < 40; i++) {
        double mid = 0.5 * (lo + hi);
        *(side * (fir_amplitude(h, m + 1, fc + side * mid / m) - level) > 0 ? &lo : &hi) = mid;
    }
    return hi;
}

/* S04: every design keeps the attenuation of the table, in the stopband and in the passband. */
static void test_fir_meets_specification(void)
{
    static const double fc[3] = {0.2, 0.25, 0.3};
    int compared = 0;
    for (int w = 0; w < 4; w++) {
        double delta, u, least = INFINITY;
        edge_limits(w, &delta, &u);
        for (int m = 100; m <= MMAX; m *= 2) {
            for (int c = 0; c < 3; c++) {
                double pass, stop;
                if (fir_lowpass((WindowKind)w, m, fc[c], h) != 0) {
                    continue;
                }
                deviations(m, fc[c], u, &pass, &stop);
                double a = -20 * log10(worse(pass, stop));
                least = -worse(-least, -a);
                compared++;
            }
        }
        printf("  window %d: least attenuation %.3f dB (table %.0f dB)\n", w, least, ATTENUATION[w]);
        CHECK(least >= ATTENUATION[w] - 0.5);
    }
    CHECK(compared == 36);
}

/* S04: the ripple of a long filter is that of the limit, whatever the order. */
static void test_fir_ripple_limit(void)
{
    double err = 0;
    int compared = 0;
    for (int w = 0; w < 4; w++) {
        double delta, u, pass = NAN, stop = NAN;
        edge_limits(w, &delta, &u);
        if (fir_lowpass((WindowKind)w, MMAX, 0.25, h) == 0) {
            deviations(MMAX, 0.25, u, &pass, &stop);
            compared++;
        }
        printf("  window %d: passband %.3f dB, stopband %.3f dB, limit %.3f dB\n", w,
               20 * log10(pass), 20 * log10(stop), 20 * log10(delta));
        err = worse(err, fabs(20 * log10(pass / delta)));
        err = worse(err, fabs(20 * log10(stop / delta)));
    }
    CHECK(compared == 4);
    CHECK_LE(err, 0.5);
}

/* S05: the width of the transition from 1 - delta to delta, times m; half the amplitude at fc. */
static void test_fir_transition_width(void)
{
    double err = 0, table = 0, half = 0;
    int compared = 0;
    for (int w = 0; w < 4; w++) {
        double delta, u;
        edge_limits(w, &delta, &u);
        for (int m = 100; m <= MMAX; m *= 2) {
            if (fir_lowpass((WindowKind)w, m, 0.25, h) != 0) {
                continue;
            }
            half = worse(half, fabs(fir_amplitude(h, m + 1, 0.25) - 0.5));
            double width = reach(m, 0.25, delta, 1) + reach(m, 0.25, 1 - delta, -1);
            compared++;
            if (m == MMAX) {
                printf("  window %d: width %.4f / m, limit %.4f, table %.1f\n", w, width, 2 * u,
                       WIDTH[w]);
                err = worse(err, fabs(width / (2 * u) - 1));
                table = worse(table, fabs(width - WIDTH[w]));
            }
        }
    }
    CHECK(compared == 12);
    CHECK_LE(err, 0.01);
    CHECK_LE(table, 0.15);
    CHECK_LE(half, 0.003);
}

/* The coefficients are symmetric, so the phase is a pure delay. */
static void test_fir_symmetry_and_refusals(void)
{
    int same = 0;
    CHECK(fir_lowpass(WINDOW_HAMMING, 50, 0.13, h) == 0);
    for (int i = 0; i <= 50; i++) {
        same += h[i] == h[50 - i];
    }
    CHECK(same == 51);
    CHECK_REL(h[25], 0.26, 1e-15);
    CHECK(fir_lowpass(WINDOW_HANN, 51, 0.1, h) == -1 && fir_lowpass(WINDOW_HANN, 0, 0.1, h) == -1);
    CHECK(fir_lowpass(WINDOW_HANN, 50, 0, h) == -1 && fir_lowpass(WINDOW_HANN, 50, 0.5, h) == -1);
    CHECK(fir_lowpass(WINDOW_HANN, 50, NAN, h) == -1 && fir_lowpass(WINDOW_KINDS, 50, 0.1, h) == -1);
    CHECK(isnan(fir_amplitude(h, 0, 0.1)) && isnan(fir_amplitude(h, 51, NAN)));
}

int main(void)
{
    RUN(test_fir_meets_specification);
    RUN(test_fir_ripple_limit);
    RUN(test_fir_transition_width);
    RUN(test_fir_symmetry_and_refusals);
    CHECK_DONE();
}

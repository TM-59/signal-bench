/* Butterworth low-pass filters by the bilinear transform against closed forms (S06 and S07 of
 * docs/theory/03-iir-bilinear.md), which are written out here, independently of src/iir.c. */
#include "../src/iir.h"
#include "check.h"

#include <math.h>

static const double PI = 3.14159265358979323846;

enum { RATIOS = 8, N = 40000 };

static const double RATIO[RATIOS] = {0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.45}; /* fc / fs */
static const double FS = 48000;

/* The frequency at which the gain falls to 1 / sqrt(2), by bisection between 0 and fs / 2. */
static double half_power(const Biquad *s, int count)
{
    double lo = 0, hi = FS / 2;
    if (!(iir_gain(s, count, 0, FS) > sqrt(0.5)) || !(iir_gain(s, count, hi, FS) < sqrt(0.5))) {
        return NAN;
    }
    for (int i = 0; i < 80; i++) {
        double mid = 0.5 * (lo + hi);
        *(iir_gain(s, count, mid, FS) > sqrt(0.5) ? &lo : &hi) = mid;
    }
    return hi;
}

/* S07: with pre-warping the measured -3 dB point is the design frequency; without it, it lies at
 * (fs / pi) atan(pi fc / fs). */
static void test_iir_half_power_point(void)
{
    double err = 0, plain = 0;
    int compared = 0;
    for (int order = 1; order <= 10; order++) {
        for (int r = 0; r < RATIOS; r++) {
            Biquad s[IIR_SECTIONS_MAX];
            double fc = RATIO[r] * FS;
            int count = butterworth_lowpass(order, fc, FS, 1, s);
            if (count < 1) {
                continue;
            }
            err = worse(err, fabs(half_power(s, count) / fc - 1));
            count = butterworth_lowpass(order, fc, FS, 0, s);
            double moved = FS / PI * atan(PI * fc / FS);
            plain = worse(plain, fabs(half_power(s, count) / moved - 1));
            compared++;
        }
    }
    CHECK(compared == 80);
    CHECK_LE(err, 1e-3);
    CHECK_LE(plain, 1e-3);
}

/* S06: |H|^2 = 1 / (1 + (tan(pi f / fs) / tan(pi fc / fs))^(2 order)) from 0 to fs / 2. */
static void test_iir_butterworth_response(void)
{
    double err = 0;
    int compared = 0;
    for (int order = 1; order <= 10; order++) {
        for (int r = 0; r < RATIOS; r++) {
            Biquad s[IIR_SECTIONS_MAX];
            int count = butterworth_lowpass(order, RATIO[r] * FS, FS, 1, s);
            for (int i = 0; i < 500 && count > 0; i++) {
                double x = tan(PI * i / 1000) / tan(PI * RATIO[r]);
                double want = 1 / sqrt(1 + pow(x, 2 * order));
                err = worse(err, fabs(iir_gain(s, count, i * FS / 1000, FS) - want));
            }
            compared += count == (order + 1) / 2;
        }
    }
    CHECK(compared == 80);
    CHECK_LE(err, 1e-9);
}

/* S06: every section has its poles inside the unit circle (Jury's conditions for order two). */
static void test_iir_stable(void)
{
    int stable = 0, sections = 0;
    for (int order = 1; order <= IIR_ORDER_MAX; order++) {
        for (int r = 0; r < RATIOS; r++) {
            Biquad s[IIR_SECTIONS_MAX];
            int count = butterworth_lowpass(order, RATIO[r] * FS, FS, 1, s);
            for (int i = 0; i < count; i++) {
                stable += fabs(s[i].a2) < 1 && fabs(s[i].a1) < 1 + s[i].a2;
                sections++;
            }
        }
    }
    CHECK(sections == 8 * 72);
    CHECK(stable == sections);
}

/* The filter that runs: a sine at the cutoff leaves with 1 / sqrt(2) of its amplitude, a constant
 * unchanged. The amplitude is the DFT over whole periods after the start has died out. */
static void test_iir_runs(void)
{
    static double x[N], y[N];
    double err = 0;
    int compared = 0;
    for (int order = 1; order <= 8; order++) {
        Biquad s[IIR_SECTIONS_MAX];
        int count = butterworth_lowpass(order, FS / 20, FS, 1, s);
        double re = 0, im = 0;
        for (int i = 0; i < N; i++) {
            x[i] = 1 + sin(2 * PI * (i % 20) / 20);
        }
        if (count < 1 || iir_filter(s, count, x, N, y) != 0) {
            continue;
        }
        double mean = 0;
        for (int i = N - 2000; i < N; i++) {
            re += y[i] * cos(2 * PI * (i % 20) / 20) / 1000;
            im += y[i] * sin(2 * PI * (i % 20) / 20) / 1000;
            mean += y[i] / 2000;
        }
        err = worse(err, fabs(hypot(re, im) - sqrt(0.5)));
        err = worse(err, fabs(mean - 1));
        compared++;
    }
    CHECK(compared == 8);
    CHECK_LE(err, 1e-9);
}

static void test_iir_refusals(void)
{
    Biquad s[IIR_SECTIONS_MAX];
    double x[2] = {1, 1};
    CHECK(butterworth_lowpass(3, 1000, FS, 1, s) == 2);
    CHECK(butterworth_lowpass(0, 1000, FS, 1, s) == -1 && butterworth_lowpass(17, 1000, FS, 1, s) == -1);
    CHECK(butterworth_lowpass(2, 0, FS, 1, s) == -1 && butterworth_lowpass(2, FS / 2, FS, 1, s) == -1);
    CHECK(butterworth_lowpass(2, NAN, FS, 1, s) == -1 && butterworth_lowpass(2, 1, INFINITY, 1, s) == -1);
    CHECK(isnan(iir_gain(s, 0, 1, FS)) && isnan(iir_gain(s, 1, 1, 0)));
    CHECK(iir_filter(s, 0, x, 2, x) == -1 && iir_filter(s, 1, x, 0, x) == -1);
}

int main(void)
{
    RUN(test_iir_half_power_point);
    RUN(test_iir_butterworth_response);
    RUN(test_iir_stable);
    RUN(test_iir_runs);
    RUN(test_iir_refusals);
    CHECK_DONE();
}

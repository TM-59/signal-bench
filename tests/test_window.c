/* Spectral windows against their known figures (S08 and S09 of docs/theory/04-spectral-windows.md).
 * The transform of a long window is written out here, independently of src/window.c. */
#include "../src/window.h"
#include "check.h"

#include <math.h>

static const double PI = 3.14159265358979323846;

enum { N = 1024, PER = 64 };

static const double A[4][3] = {{1, 0, 0}, {0.5, 0.5, 0}, {0.54, 0.46, 0}, {0.42, 0.5, 0.08}};
static const int NULL_AT[4] = {1, 2, 2, 3}; /* the end of the main lobe, bins */

/* Harris, Proceedings of the IEEE 66 (1978), table 1: highest sidelobe (dB, whole), fall-off of the
 * sidelobes (dB per octave) and equivalent noise bandwidth (bins). */
static const double SIDELOBE[4] = {-13, -32, -43, -58}, FALL[4] = {-6, -18, -6, -18};
static const double NOISE[4] = {1.00, 1.50, 1.36, 1.73};

static double w[N], x[N];

static double sinc(double v)
{
    return v == 0 ? 1 : sin(PI * v) / (PI * v);
}

/* The transform of a0 + a1 cos(2 pi t) + a2 cos(4 pi t), |t| <= 1/2, over its value at 0. */
static double limit(int k, double nu)
{
    double s = A[k][0] * sinc(nu);
    for (int j = 1; j <= 2; j++) {
        s += A[k][j] / 2 * (sinc(nu - j) + sinc(nu + j));
    }
    return fabs(s) / A[k][0];
}

/* The distance at which two tones have to be for limit to be 1/2 half way between them. */
static double six_db_width(int k)
{
    double lo = 0, hi = NULL_AT[k];
    for (int i = 0; i < 50; i++) {
        double mid = 0.5 * (lo + hi);
        *(limit(k, mid) > 0.5 ? &lo : &hi) = mid;
    }
    return 2 * hi;
}

/* S08: the highest sidelobe over the first 40 bins beyond the main lobe. */
static void test_window_sidelobes(void)
{
    double err = 0, table = 0, nulls = 0;
    int compared = 0;
    for (int k = 0; k < 4; k++) {
        double top = 0, want = 0;
        compared += window_fill((WindowKind)k, N, 1, w) == 0;
        for (int i = 0; i <= 40 * PER; i++) {
            double nu = NULL_AT[k] + (double)i / PER;
            top = worse(top, window_response(w, N, nu));
            want = worse(want, limit(k, nu));
        }
        for (int j = NULL_AT[k]; j < 40; j++) { /* the zeros of the transform lie on the bins */
            nulls = worse(nulls, window_response(w, N, j));
        }
        printf("  window %d: %.3f dB, long window %.3f dB, table %.0f dB\n", k, 20 * log10(top),
               20 * log10(want), SIDELOBE[k]);
        err = worse(err, fabs(20 * log10(top / want)));
        table = worse(table, fabs(20 * log10(top) - SIDELOBE[k]));
    }
    CHECK(compared == 4);
    CHECK_LE(err, 0.05);
    CHECK_LE(table, 1);
    CHECK_LE(nulls, 1e-12);
}

/* S08: how fast the sidelobes fall, from the lobe at 16.5 bins to the one at 32.5 bins. */
static void test_window_fall_off(void)
{
    double err = 0;
    int compared = 0;
    for (int k = 0; k < 4; k++) {
        compared += window_fill((WindowKind)k, N, 1, w) == 0;
        double fall = 20 * log10(window_response(w, N, 32.5) / window_response(w, N, 16.5)) / log2(32.5 / 16.5);
        printf("  window %d: %.2f dB per octave\n", k, fall);
        err = worse(err, fabs(fall - FALL[k]));
    }
    CHECK(compared == 4);
    CHECK_LE(err, 0.5);
}

/* S09: noise bandwidth and the width at which the window has fallen to one half. */
static void test_window_widths(void)
{
    double noise = 0, rounded = 0, six = 0;
    int compared = 0;
    for (int k = 0; k < 4; k++) {
        compared += window_fill((WindowKind)k, N, 1, w) == 0;
        const double *a = A[k];
        double b = window_noise_bandwidth(w, N), lo = 0, hi = NULL_AT[k];
        noise = worse(noise, fabs(b - (a[0] * a[0] + (a[1] * a[1] + a[2] * a[2]) / 2) / (a[0] * a[0])));
        rounded = worse(rounded, fabs(b - NOISE[k]));
        for (int i = 0; i < 50; i++) {
            double mid = 0.5 * (lo + hi);
            *(window_response(w, N, mid) > 0.5 ? &lo : &hi) = mid;
        }
        printf("  window %d: noise bandwidth %.4f, 6 dB width %.4f bins, long window %.4f\n", k, b, 2 * hi,
               six_db_width(k));
        six = worse(six, fabs(2 * hi - six_db_width(k)));
    }
    CHECK(compared == 4);
    CHECK_LE(noise, 1e-12);
    CHECK_LE(rounded, 0.01);
    CHECK_LE(six, 0.01);
}

/* S08 at work: a tone 60 dB below another, 20 bins away and both between bins. */
static void test_window_weak_tone(void)
{
    static const double at = 100.5, weak = 120.5;
    double shown[4] = {NAN, NAN, NAN, NAN};
    for (int i = 0; i < N; i++) {
        x[i] = cos(2 * PI * at * i / N) + 1e-3 * cos(2 * PI * weak * i / N + 1);
    }
    for (int k = 0; k < 4; k++) {
        if (window_fill((WindowKind)k, N, 1, w) == 0) {
            /* The strong tone has the zeros of its transform at whole distances; take the largest
             * reading within half a bin of the weak one. */
            shown[k] = 0;
            for (int j = -8; j <= 8; j++) {
                shown[k] = worse(shown[k], windowed_amplitude(x, w, N, weak + j / 16.0));
            }
        }
        printf("  window %d: shows %.5f where the tone has 0.00100\n", k, shown[k]);
    }
    CHECK(shown[WINDOW_RECTANGULAR] > 0.01);
    CHECK(fabs(shown[WINDOW_HANN] / 1e-3 - 1) < 0.1);
    CHECK(fabs(shown[WINDOW_BLACKMAN] / 1e-3 - 1) < 0.1);
}

/* S09 at work: two equal tones, in phase in the middle of the record, show a dip between them only
 * when they are further apart than the 6 dB width. */
static void test_window_resolution(void)
{
    int agree = 0;
    for (int k = 0; k < 4; k++) {
        for (int side = -1; side <= 1; side += 2) {
            double d = six_db_width(k) * (1 + 0.1 * side), lo = 200 - d / 2, hi = 200 + d / 2;
            if (window_fill((WindowKind)k, N, 1, w) != 0) {
                continue;
            }
            for (int i = 0; i < N; i++) {
                double t = (double)(i - N / 2) / N;
                x[i] = cos(2 * PI * lo * t) + cos(2 * PI * hi * t);
            }
            double middle = windowed_amplitude(x, w, N, 200), tone = windowed_amplitude(x, w, N, lo);
            printf("  window %d, %.2f bins apart: %.4f between, %.4f at a tone\n", k, d, middle, tone);
            agree += side > 0 ? middle < 1 : middle > 1; /* one tone alone shows 1 */
        }
    }
    CHECK(agree == 8);
}

static void test_window_refusals(void)
{
    double z[4] = {1, -1, 1, -1};
    CHECK(window_fill(WINDOW_HANN, 0, 1, z) == -1 && window_fill(WINDOW_HANN, 1, 0, z) == -1);
    CHECK(window_fill(WINDOW_KINDS, 4, 1, z) == -1 && window_name(WINDOW_KINDS) == NULL);
    CHECK(isnan(window_response(z, 4, 1)) && isnan(window_response(z, 0, 1)));
    CHECK(isnan(window_noise_bandwidth(z, 4)) && isnan(windowed_amplitude(z, z, 4, 1)));
    CHECK(window_fill(WINDOW_HANN, 4, 1, z) == 0 && z[0] == 0 && z[2] == 1 && z[1] == z[3]);
}

int main(void)
{
    RUN(test_window_sidelobes);
    RUN(test_window_fall_off);
    RUN(test_window_widths);
    RUN(test_window_weak_tone);
    RUN(test_window_resolution);
    RUN(test_window_refusals);
    CHECK_DONE();
}

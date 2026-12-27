/* The lines of AM and FM signals and their bandwidth against theory (S10 to S12 of
 * docs/theory/05-modulation.md). The Bessel functions are integrated here. */
#include "../src/modulation.h"
#include "../src/sampling.h"
#include "check.h"

#include <math.h>
#include <stdlib.h>

static const double PI = 3.14159265358979323846;

enum { N = 8192, FC = 2048, FM = 40 }; /* one bin is 1 Hz at fs = N */

static double x[N], mag[N / 2 + 1];

/* J_n(b), the mean of cos(n t - b sin t) over a period; the trapezoidal rule on 256 points is
 * exact to rounding for the n and b used here. */
static double bessel(int n, double b)
{
    double sum = 0;
    for (int i = 0; i < 256; i++) {
        double t = 2 * PI * i / 256;
        sum += cos(n * t - b * sin(t));
    }
    return sum / 256;
}

/* The largest difference between the amplitudes 2 |X_k| / n and want at the lines fc + k fm,
 * |k| <= lines, and zero at every other bin. */
static double line_error(const double *want, int lines)
{
    double err = 0;
    for (int f = 1; f < N / 2; f++) {
        int off = abs(f - FC), k = off / FM;
        double w = off % FM == 0 && k <= lines ? fabs(want[k]) : 0;
        err = worse(err, fabs(2 * mag[f] / N - w));
    }
    return err;
}

/* S10: the carrier with 1, two lines with depth / 2, nothing else; 2 fm hold all the power. */
static void test_am_lines(void)
{
    static const double depths[3] = {0.3, 0.8, 1};
    double err = 0, share = 0;
    int compared = 0, wide = 0;
    for (int d = 0; d < 3; d++) {
        if (am_signal(FC, FM, depths[d], N, N, x) != 0 || spectrum(x, N, mag) != 0) {
            continue;
        }
        double want[2] = {1, depths[d] / 2}, total = 0;
        err = worse(err, line_error(want, 1));
        for (int k = 1; k < N / 2; k++) {
            total += mag[k] * mag[k];
        }
        double side = (mag[FC - FM] * mag[FC - FM] + mag[FC + FM] * mag[FC + FM]) / total;
        share = worse(share, fabs(side - depths[d] * depths[d] / (2 + depths[d] * depths[d])));
        wide += occupied_bandwidth(mag, N / 2, FC, 1 - 1e-9) == 2 * FM;
        compared++;
    }
    CHECK(compared == 3);
    CHECK_LE(err, 1e-10);
    CHECK_LE(share, 1e-10);
    CHECK(wide == 3);
}

/* S11: the line at fc + k fm has the amplitude |J_k(beta)|. */
static void test_fm_lines(void)
{
    static const double betas[6] = {0.1, 0.5, 1, 2.404825557695773, 5, 10};
    double err = 0, null = NAN;
    int compared = 0;
    for (int b = 0; b < 6; b++) {
        double want[41];
        for (int k = 0; k <= 40; k++) {
            want[k] = bessel(k, betas[b]);
        }
        if (fm_signal(FC, FM, betas[b], N, N, x) != 0 || spectrum(x, N, mag) != 0) {
            continue;
        }
        err = worse(err, line_error(want, 40));
        if (b == 3) {
            null = 2 * mag[FC] / N; /* the first zero of J_0: no carrier left */
        }
        compared++;
    }
    CHECK(compared == 6);
    CHECK_LE(err, 1e-10);
    CHECK_LE(null, 1e-10);
}

/* S12: for beta = 1 .. 20 the band that holds 98 % of the power is 2 K fm, K the first number with
 * J_0^2 + 2 (J_1^2 + .. + J_K^2) >= 0.98, and is no wider than Carson's 2 (beta + 1) fm, which
 * itself holds at least 98 %. */
static void test_fm_carson(void)
{
    int equal = 0, within = 0;
    double least = 1, err = 0;
    for (int beta = 1; beta <= 20; beta++) {
        if (fm_signal(FC, FM, beta, N, N, x) != 0 || spectrum(x, N, mag) != 0) {
            continue;
        }
        double sum = bessel(0, beta) * bessel(0, beta), carson = sum, held = 0, total = 0;
        int k = 0;
        while (sum < 0.98) {
            k++;
            sum += 2 * bessel(k, beta) * bessel(k, beta);
        }
        for (int j = 1; j <= beta + 1; j++) {
            carson += 2 * bessel(j, beta) * bessel(j, beta);
        }
        for (int f = 1; f < N / 2; f++) {
            total += mag[f] * mag[f];
            held += abs(f - FC) <= (beta + 1) * FM ? mag[f] * mag[f] : 0;
        }
        int measured = occupied_bandwidth(mag, N / 2, FC, 0.98);
        equal += measured == 2 * k * FM;
        within += measured > 0 && measured <= 2 * (beta + 1) * FM;
        err = worse(err, fabs(held / total - carson));
        least = -worse(-least, -held / total);
        if (beta == 1 || beta % 5 == 0) {
            printf("  beta = %2d: 98 %% in %4d Hz, Carson %4d Hz with %.5f of the power\n", beta, measured,
                   2 * (beta + 1) * FM, held / total);
        }
    }
    CHECK(equal == 20);
    CHECK(within == 20);
    CHECK(least >= 0.98);
    CHECK_LE(err, 1e-10);
}

static void test_modulation_refusals(void)
{
    double flat[5] = {0, 0, 1, 0, 0};
    CHECK(am_signal(100, 10, 0.5, 1000, 4, x) == 0 && x[0] == 1.5);
    CHECK(fm_signal(100, 10, 0.5, 1000, 4, x) == 0 && x[0] == 1);
    CHECK(am_signal(495, 10, 0.5, 1000, 4, x) == -1 && am_signal(5, 10, 0.5, 1000, 4, x) == -1);
    CHECK(am_signal(100, 10, -1, 1000, 4, x) == -1 && am_signal(100, 10, 0.5, 1000, 0, x) == -1);
    CHECK(fm_signal(100, 0, 1, 1000, 4, x) == -1 && fm_signal(100, 10, NAN, 1000, 4, x) == -1);
    CHECK(occupied_bandwidth(flat, 4, 2, 0.98) == 0 && occupied_bandwidth(flat, 4, 9, 0.98) == -1);
    CHECK(occupied_bandwidth(flat, 4, 2, 1.5) == -1);
}

int main(void)
{
    RUN(test_am_lines);
    RUN(test_fm_lines);
    RUN(test_fm_carson);
    RUN(test_modulation_refusals);
    CHECK_DONE();
}

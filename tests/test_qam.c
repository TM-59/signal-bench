/* Error rates of square QAM against the closed form (S13 and S14 of docs/theory/06-qam-noise.md),
 * which is written out here, independently of src/qam.c. */
#include "../src/qam.h"
#include "check.h"

#include <math.h>

enum { SIZES = 3, LEVELS = 5, SYMBOLS = 1000000 };

static const int M[SIZES] = {4, 16, 64};
static const double GAP[LEVELS] = {1, 1.5, 2, 2.5, 3}; /* half the distance of neighbours over sigma */

static double upper_tail(double x)
{
    return 0.5 * erfc(x / sqrt(2));
}

/* Es / N0 at which half the distance of two neighbours is gap standard deviations of the noise. */
static double ratio(int m, double gap)
{
    return gap * gap * (m - 1) / 3;
}

/* 1 - (1 - p)^2 with p = 2 (1 - 1 / sqrt(m)) Q(sqrt(3 Es / N0 / (m - 1))). */
static double symbol_error_rate(int m, double esn0)
{
    double p = 2 * (1 - 1 / sqrt(m)) * upper_tail(sqrt(3 * esn0 / (m - 1)));
    return 1 - (1 - p) * (1 - p);
}

/* S14: every simulated rate within the 99.9 % interval of a binomial count around theory, and the
 * 15 deviations together within the 99.9 % point of chi-square with 15 degrees of freedom. */
static void test_qam_symbol_errors(void)
{
    double worst = 0, chi = 0;
    int compared = 0;
    for (int s = 0; s < SIZES; s++) {
        for (int l = 0; l < LEVELS; l++) {
            QamCount c = {0, 0, 0};
            double esn0 = ratio(M[s], GAP[l]), want = symbol_error_rate(M[s], esn0);
            if (qam_simulate(M[s], esn0, SYMBOLS, 2026 + 10 * s + l, &c) != 0) {
                continue;
            }
            double z = ((double)c.symbol_errors - SYMBOLS * want) / sqrt(SYMBOLS * want * (1 - want));
            printf("  %2d-QAM, %5.2f dB: %.6f simulated, %.6f in theory, %+.2f sigma\n", M[s],
                   10 * log10(esn0), (double)c.symbol_errors / SYMBOLS, want, z);
            worst = worse(worst, fabs(z));
            chi = worse(chi, chi + z * z);
            compared += c.symbols == SYMBOLS;
        }
    }
    CHECK(compared == SIZES * LEVELS);
    CHECK_LE(worst, 3.2905);
    CHECK_LE(chi, 37.697);
}

/* S14: with the Gray code an error to a neighbour costs one bit, so at a low error rate the bit
 * errors are little more than the symbol errors. */
static void test_qam_gray_code(void)
{
    int neighbours = 0, single = 0;
    for (int s = 0; s < SIZES; s++) {
        for (int a = 0; a < M[s]; a++) {
            for (int b = 0; b < a; b++) {
                double ai = NAN, aq = NAN, bi = NAN, bq = NAN, step = sqrt(6.0 / (M[s] - 1));
                qam_point(M[s], a, &ai, &aq);
                qam_point(M[s], b, &bi, &bq);
                if (fabs(hypot(ai - bi, aq - bq) - step) < 1e-9) {
                    int diff = a ^ b;
                    neighbours++;
                    single += (diff & (diff - 1)) == 0;
                }
            }
        }
    }
    CHECK(neighbours == 4 + 24 + 112); /* 2 r (r - 1) for r levels per axis */
    CHECK(single == neighbours);
    QamCount c = {0, 0, 0};
    CHECK(qam_simulate(16, ratio(16, 3), SYMBOLS, 77, &c) == 0);
    CHECK(c.symbol_errors > 0 && c.bit_errors >= c.symbol_errors);
    CHECK((double)c.bit_errors <= 1.01 * (double)c.symbol_errors);
}

/* S13: unit mean energy, neighbours sqrt(6 / (m - 1)) apart, and every point decided as itself. */
static void test_qam_constellation(void)
{
    static const int all[5] = {4, 16, 64, 256, 1024};
    double energy = 0, spacing = 0;
    int right = 0, points = 0;
    for (int s = 0; s < 5; s++) {
        double sum = 0, least = INFINITY, i0 = NAN, q0 = NAN;
        qam_point(all[s], 0, &i0, &q0);
        for (int a = 0; a < all[s]; a++) {
            double i = NAN, q = NAN;
            if (qam_point(all[s], a, &i, &q) == 0) {
                /* noise up to just under half the spacing does not change the decision */
                double e = 0.499 * sqrt(6.0 / (all[s] - 1));
                right += qam_decide(all[s], i + e, q - e) == a && qam_decide(all[s], i - e, q + e) == a;
            }
            sum += i * i + q * q;
            if (a > 0) {
                least = -worse(-least, -hypot(i - i0, q - q0));
            }
            points++;
        }
        energy = worse(energy, fabs(sum / all[s] - 1));
        spacing = worse(spacing, fabs(least / sqrt(6.0 / (all[s] - 1)) - 1));
    }
    CHECK(right == points && points == 1364);
    CHECK_LE(energy, 1e-12);
    CHECK_LE(spacing, 1e-12);
}

static void test_qam_refusals(void)
{
    QamCount a = {0, 0, 0}, b = {0, 0, 0};
    double i, q;
    CHECK(qam_simulate(16, 10, 1000, 5, &a) == 0 && qam_simulate(16, 10, 1000, 5, &b) == 0);
    CHECK(a.symbol_errors == b.symbol_errors && a.bit_errors == b.bit_errors);
    CHECK(qam_simulate(8, 10, 10, 1, &a) == -1 && qam_simulate(16, 0, 10, 1, &a) == -1);
    CHECK(qam_simulate(16, NAN, 10, 1, &a) == -1 && qam_simulate(16, 10, 0, 1, &a) == -1);
    CHECK(qam_point(16, 16, &i, &q) == -1 && qam_point(16, -1, &i, &q) == -1);
    CHECK(qam_decide(32, 0, 0) == -1 && qam_decide(16, NAN, 0) == -1);
}

int main(void)
{
    RUN(test_qam_constellation);
    RUN(test_qam_symbol_errors);
    RUN(test_qam_gray_code);
    RUN(test_qam_refusals);
    CHECK_DONE();
}

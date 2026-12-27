/* Square quadrature amplitude modulation (QAM) over a channel with white Gaussian noise. */
#include "qam.h"

#include <math.h>
#include <stdint.h>

static const double PI = 3.14159265358979323846;

/* Bits per axis, or 0 for an unsupported size. */
static int axis_bits(int m)
{
    for (int b = 1; b <= 5; b++) {
        if (m == 1 << (2 * b)) {
            return b;
        }
    }
    return 0;
}

/* The level 0 .. 2^b - 1 whose Gray code is code. */
static int from_gray(int code)
{
    int level = 0;
    for (; code; code >>= 1) {
        level ^= code;
    }
    return level;
}

/* The distance of neighbouring points for the mean energy 1. */
static double spacing(int m)
{
    return sqrt(6.0 / (m - 1));
}

int qam_point(int m, int symbol, double *i, double *q)
{
    const int b = axis_bits(m);
    if (!b || symbol < 0 || symbol >= m || !i || !q) {
        return -1;
    }
    const int levels = 1 << b;
    *i = (from_gray(symbol >> b) - 0.5 * (levels - 1)) * spacing(m);
    *q = (from_gray(symbol & (levels - 1)) - 0.5 * (levels - 1)) * spacing(m);
    return 0;
}

/* The Gray code of the level nearest to v. */
static int decide(int levels, double v, double d)
{
    double level = round(v / d + 0.5 * (levels - 1));
    int l = level < 0 ? 0 : level > levels - 1 ? levels - 1 : (int)level;
    return l ^ (l >> 1);
}

int qam_decide(int m, double i, double q)
{
    const int b = axis_bits(m);
    if (!b || isnan(i) || isnan(q)) {
        return -1;
    }
    return decide(1 << b, i, spacing(m)) << b | decide(1 << b, q, spacing(m));
}

/* SplitMix64 (Steele, Lea and Flood, 2014). */
static uint64_t next(uint64_t *state)
{
    uint64_t z = *state += 0x9e3779b97f4a7c15u;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebu;
    return z ^ (z >> 31);
}

int qam_simulate(int m, double esn0, long symbols, unsigned long long seed, QamCount *count)
{
    if (!axis_bits(m) || !isfinite(esn0) || esn0 <= 0 || symbols < 1 || !count) {
        return -1;
    }
    const double sigma = sqrt(0.5 / esn0);
    uint64_t state = seed;
    *count = (QamCount){symbols, 0, 0};
    for (long k = 0; k < symbols; k++) {
        int sent = (int)(next(&state) >> 32 & (uint64_t)(m - 1));
        double i, q;
        qam_point(m, sent, &i, &q);
        /* Box and Muller: two independent Gaussian numbers from two uniform ones in (0, 1]. */
        double u = ((double)(next(&state) >> 11) + 1) / 9007199254740992.0;
        double angle = 2 * PI * ((double)(next(&state) >> 11) / 9007199254740992.0);
        double r = sigma * sqrt(-2 * log(u));
        int wrong = sent ^ qam_decide(m, i + r * cos(angle), q + r * sin(angle));
        count->symbol_errors += wrong != 0;
        for (; wrong; wrong &= wrong - 1) {
            count->bit_errors++;
        }
    }
    return 0;
}

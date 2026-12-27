/* Figures of docs/theory/06-qam-noise.md. */
#include "../src/qam.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { RECEIVED = 1500, N = 251, DOTS = 10 };

/* A linear congruential generator for the cloud of the first figure, uniform in (0, 1). */
static double uniform(void)
{
    static unsigned long long state = 6;
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return ((double)(state >> 11) + 0.5) / 9007199254740992.0;
}

static int constellation(void)
{
    static double ri[RECEIVED], rq[RECEIVED], pi[16], pq[16];
    const double sigma = sqrt(0.5 / pow(10, 1.7)), turn = 2 * acos(-1);
    int wrong = 0;
    for (int s = 0; s < 16; s++) {
        if (qam_point(16, s, &pi[s], &pq[s]) != 0) {
            return -1;
        }
    }
    for (int k = 0; k < RECEIVED; k++) {
        int s = (int)(16 * uniform());
        double r = sigma * sqrt(-2 * log(uniform())), a = turn * uniform();
        ri[k] = pi[s] + r * cos(a);
        rq[k] = pq[s] + r * sin(a);
        wrong += qam_decide(16, ri[k], rq[k]) != s;
    }
    fprintf(values, "| qam-constellation.svg | 16-QAM, Es/N0 = 17 dB, %d symbols | %d decided wrongly |\n",
            RECEIVED, wrong);
    Series s[2] = {{"received", ri, rq, RECEIVED, "#aec7e8", SVG_DOTS},
                   {"sent", pi, pq, 16, "#d62728", SVG_DOTS}};
    Chart c = {"16-QAM received at Es/N0 = 17 dB", "in-phase", "quadrature", -1.5, 1.5, -1.5, 1.5, NULL, 0,
               6};
    return svg_plot(fig_path("qam-constellation.svg"), &c, s, 2);
}

static double theory(int m, double esn0)
{
    double p = (1 - 1 / sqrt(m)) * erfc(sqrt(1.5 * esn0 / (m - 1)));
    return p * (2 - p); /* 1 - (1 - p)^2 without cancellation */
}

static int error_rate(void)
{
    static const int sizes[3] = {4, 16, 64};
    static const char *names[3] = {"4-QAM", "16-QAM", "64-QAM"};
    static const char *colors[3] = {"#1f77b4", "#2ca02c", "#d62728"};
    static double db[N], line[3][N], x[3][DOTS], y[3][DOTS];
    Series s[6];
    for (int c = 0; c < 3; c++) {
        for (int i = 0; i < N; i++) {
            db[i] = 25.0 * i / (N - 1);
            line[c][i] = log10(theory(sizes[c], pow(10, db[i] / 10)));
        }
        for (int i = 0; i < DOTS; i++) {
            QamCount count;
            x[c][i] = 6 * c + 1 + i;
            double esn0 = pow(10, x[c][i] / 10);
            if (qam_simulate(sizes[c], esn0, 1000000, 100 * c + i + 1, &count) != 0 ||
                count.symbol_errors == 0) {
                return -1;
            }
            y[c][i] = log10((double)count.symbol_errors / (double)count.symbols);
            if (i == DOTS - 1) {
                fprintf(values, "| qam-error-rate.svg | %s, Es/N0 = %.0f dB, 10^6 symbols | symbol error "
                                "rate %.6f (theory %.6f), bit error rate %.6f |\n",
                        names[c], x[c][i], (double)count.symbol_errors / 1e6, theory(sizes[c], esn0),
                        (double)count.bit_errors / 1e6 / log2(sizes[c]));
            }
        }
        s[c] = (Series){names[c], db, line[c], N, colors[c], SVG_LINE};
        s[c + 3] = (Series){c == 0 ? "qam_simulate (dots)" : NULL, x[c], y[c], DOTS, colors[c], SVG_DOTS};
    }
    Chart c = {"Symbol error rate of square QAM", "Es / N0 (dB)", "log10 of the symbol error rate", 0, 25,
               -5, 0, NULL, 0, 5};
    return svg_plot(fig_path("qam-error-rate.svg"), &c, s, 6);
}

int figs_qam(void)
{
    return constellation() | error_rate();
}

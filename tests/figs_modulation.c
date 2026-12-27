/* Figures of docs/theory/05-modulation.md. */
#include "../src/modulation.h"
#include "../src/sampling.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { N = 8192, FC = 2048, FM = 40, SPAN = 400, DOTS = 40 };

static double x[N], mag[N / 2 + 1];

static double bessel(int n, double b)
{
    const double pi = acos(-1);
    double sum = 0;
    for (int i = 0; i < 256; i++) {
        double t = 2 * pi * i / 256;
        sum += cos(n * t - b * sin(t));
    }
    return sum / 256;
}

/* The bins within span of the carrier, and the lines of theory as dots. */
static int lines(const char *file, const char *title, int span, const double *line, int count)
{
    static double f[2 * SPAN + 1], a[2 * SPAN + 1], lx[2 * SPAN / FM + 1], ly[2 * SPAN / FM + 1];
    if (spectrum(x, N, mag) != 0) {
        return -1;
    }
    for (int i = 0; i <= 2 * span; i++) {
        f[i] = i - span;
        a[i] = 2 * mag[FC - span + i] / N;
    }
    for (int k = -count; k <= count; k++) {
        lx[k + count] = k * FM;
        ly[k + count] = fabs(line[k < 0 ? -k : k]);
    }
    Series s[2] = {{"spectrum, 8192 samples", f, a, 2 * span + 1, "#1f77b4", SVG_LINE},
                   {"theory", lx, ly, 2 * count + 1, "#d62728", SVG_DOTS}};
    Chart c = {title, "distance from the carrier (Hz)", "amplitude", -span, span, 0, count > 1 ? 0.5 : 1.2, NULL,
               0, count > 1 ? 10 : 6};
    return svg_plot(fig_path(file), &c, s, 2);
}

static int am(void)
{
    static const double want[2] = {1, 0.4};
    if (am_signal(FC, FM, 0.8, N, N, x) != 0 ||
        lines("am-lines.svg", "AM: carrier 2048 Hz, message 40 Hz, depth 0.8", 60, want, 1) != 0) {
        return -1;
    }
    fprintf(values, "| am-lines.svg | m = 0.8 | %.9f at the carrier, %.9f and %.9f beside it |\n",
            2 * mag[FC] / N, 2 * mag[FC - FM] / N, 2 * mag[FC + FM] / N);
    return 0;
}

static int fm(void)
{
    double want[9];
    for (int k = 0; k < 9; k++) {
        want[k] = bessel(k, 5);
    }
    if (fm_signal(FC, FM, 5, N, N, x) != 0 ||
        lines("fm-lines.svg", "FM: carrier 2048 Hz, message 40 Hz, beta = 5", SPAN, want, 8) != 0) {
        return -1;
    }
    for (int k = 0; k < 9; k += 2) {
        fprintf(values, "| fm-lines.svg | beta = 5, line %d | amplitude %.9f, abs(J_%d(5)) = %.9f |\n", k,
                2 * mag[FC + k * FM] / N, k, fabs(want[k]));
    }
    return 0;
}

static int carson(void)
{
    static double b[DOTS], band[DOTS];
    static const double rx[2] = {0, 10}, ry[2] = {2, 22};
    int above = 0;
    for (int i = 0; i < DOTS; i++) {
        b[i] = 0.25 * (i + 1);
        if (fm_signal(FC, FM, b[i], N, N, x) != 0 || spectrum(x, N, mag) != 0) {
            return -1;
        }
        band[i] = (double)occupied_bandwidth(mag, N / 2, FC, 0.98) / FM;
        above += band[i] > 2 * (b[i] + 1);
    }
    fprintf(values, "| fm-carson.svg | beta = 0.25, 0.50, .., 10.00 | the 98 %% band is wider than Carson's "
                    "rule for %d of %d |\n",
            above, DOTS);
    Series s[2] = {{"Carson: 2 (beta + 1)", rx, ry, 2, "#222222", SVG_LINE},
                   {"band with 98 % of the power", b, band, DOTS, "#d62728", SVG_DOTS}};
    Chart c = {"Bandwidth of FM over the message frequency", "modulation index beta", "bandwidth / f_m", 0,
               10, 0, 25, NULL, 0, 5};
    return svg_plot(fig_path("fm-carson.svg"), &c, s, 2);
}

int figs_modulation(void)
{
    return am() | fm() | carson();
}

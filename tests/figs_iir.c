/* Figures of docs/theory/03-iir-bilinear.md. */
#include "../src/iir.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { N = 801, DOTS = 12 };

static const double PI = 3.14159265358979323846, FS = 48; /* kHz */

static int orders(void)
{
    static const char *names[4] = {"order 1", "order 2", "order 4", "order 8"};
    static const char *colors[4] = {"#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"};
    static double f[N], db[4][N];
    Series s[4];
    for (int c = 0; c < 4; c++) {
        Biquad b[IIR_SECTIONS_MAX];
        int count = butterworth_lowpass(1 << c, 4.8, FS, 1, b);
        if (count < 1) {
            return -1;
        }
        for (int i = 0; i < N; i++) {
            f[i] = 18.0 * i / (N - 1);
            db[c][i] = 20 * log10(iir_gain(b, count, f[i], FS));
        }
        fprintf(values, "| iir-orders.svg | order %d, f_c = 4.8 kHz, f_s = 48 kHz | %.6f dB at 4.8 kHz, "
                        "%.2f dB at 9.6 kHz |\n",
                1 << c, 20 * log10(iir_gain(b, count, 4.8, FS)), 20 * log10(iir_gain(b, count, 9.6, FS)));
        s[c] = (Series){names[c], f, db[c], N, colors[c], SVG_LINE};
    }
    Chart c = {"Butterworth low-pass filters at 48 kHz", "frequency (kHz)", "gain (dB)", 0, 18, -100,
               20, "cutoff 4.8 kHz", 4.8, 6};
    return svg_plot(fig_path("iir-orders.svg"), &c, s, 4);
}

static double half_power(double fc, int prewarp)
{
    Biquad b[IIR_SECTIONS_MAX];
    int count = butterworth_lowpass(4, fc, FS, prewarp, b);
    double lo = 0, hi = FS / 2;
    for (int i = 0; i < 60; i++) {
        double mid = 0.5 * (lo + hi);
        *(iir_gain(b, count, mid, FS) > sqrt(0.5) ? &lo : &hi) = mid;
    }
    return hi;
}

static int warping(void)
{
    static double f[N], bent[N], x[DOTS], with[DOTS], without[DOTS];
    for (int i = 0; i < N; i++) {
        f[i] = 24.0 * i / (N - 1);
        bent[i] = FS / PI * atan(PI * f[i] / FS);
    }
    for (int i = 0; i < DOTS; i++) {
        x[i] = 1 + 2 * i;
        with[i] = half_power(x[i], 1);
        without[i] = half_power(x[i], 0);
        if (i % 5 == 0) {
            fprintf(values, "| iir-warping.svg | order 4, asked for %.0f kHz | -3 dB at %.6f kHz with "
                            "pre-warping, %.6f kHz without |\n",
                    x[i], with[i], without[i]);
        }
    }
    static const double ends[2] = {0, 24};
    Series s[4] = {{"the frequency asked for", ends, ends, 2, "#aaaaaa", SVG_LINE},
                   {"with pre-warping", x, with, DOTS, "#1f77b4", SVG_DOTS},
                   {"(f_s / pi) atan(pi f / f_s)", f, bent, N, "#222222", SVG_LINE},
                   {"without pre-warping", x, without, DOTS, "#d62728", SVG_DOTS}};
    Chart c = {"Where the -3 dB point falls at 48 kHz", "design frequency (kHz)",
               "measured -3 dB point (kHz)", 0, 24, 0, 24, NULL, 0, 6};
    return svg_plot(fig_path("iir-warping.svg"), &c, s, 4);
}

int figs_iir(void)
{
    return orders() | warping();
}

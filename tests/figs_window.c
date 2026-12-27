/* Figures of docs/theory/04-spectral-windows.md. */
#include "../src/svg.h"
#include "../src/window.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { N = 1024, POINTS = 1281, PAIR = 401 };

static const double PI = 3.14159265358979323846;
static const char *COLORS[4] = {"#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"};
static double w[N];

static double decibel(double a)
{
    return 20 * log10(a > 1e-7 ? a : 1e-7);
}

static int transforms(void)
{
    static const int ends[4] = {1, 2, 2, 3};
    static double nu[POINTS], db[4][POINTS];
    Series s[4];
    for (int k = 0; k < 4; k++) {
        double top = 0;
        if (window_fill((WindowKind)k, N, 1, w) != 0) {
            return -1;
        }
        for (int i = 0; i < POINTS; i++) {
            nu[i] = 20.0 * i / (POINTS - 1);
            double a = window_response(w, N, nu[i]);
            db[k][i] = decibel(a);
            top = nu[i] >= ends[k] && a > top ? a : top;
        }
        fprintf(values, "| window-transforms.svg | %s window, 1024 samples | highest sidelobe %.2f dB, noise "
                        "bandwidth %.4f bins |\n",
                window_name((WindowKind)k), decibel(top), window_noise_bandwidth(w, N));
        s[k] = (Series){window_name((WindowKind)k), nu, db[k], POINTS, COLORS[k], SVG_LINE};
    }
    Chart c = {"Leakage of four windows", "distance from the tone (bins)", "level (dB)", 0, 20, -150, 0,
               NULL, 0, 0};
    return svg_plot(fig_path("window-transforms.svg"), &c, s, 4);
}

static int resolution(void)
{
    static const WindowKind kinds[3] = {WINDOW_RECTANGULAR, WINDOW_HANN, WINDOW_BLACKMAN};
    static double x[N], nu[PAIR], a[3][PAIR];
    Series s[3];
    for (int i = 0; i < N; i++) {
        double t = (double)(i - N / 2) / N;
        x[i] = cos(2 * PI * 199 * t) + cos(2 * PI * 201 * t);
    }
    for (int k = 0; k < 3; k++) {
        if (window_fill(kinds[k], N, 1, w) != 0) {
            return -1;
        }
        for (int i = 0; i < PAIR; i++) {
            nu[i] = 194 + 12.0 * i / (PAIR - 1);
            a[k][i] = windowed_amplitude(x, w, N, nu[i]);
        }
        fprintf(values, "| window-resolution.svg | %s window, tones at bins 199 and 201 | %.4f at a tone, "
                        "%.4f half way between |\n",
                window_name(kinds[k]), windowed_amplitude(x, w, N, 199), windowed_amplitude(x, w, N, 200));
        s[k] = (Series){window_name(kinds[k]), nu, a[k], PAIR, COLORS[kinds[k]], SVG_LINE};
    }
    Chart c = {"Two equal tones two bins apart", "frequency (bins)", "amplitude shown", 194, 206, 0, 1.2,
               NULL, 0, 6};
    return svg_plot(fig_path("window-resolution.svg"), &c, s, 3);
}

int figs_window(void)
{
    return transforms() | resolution();
}

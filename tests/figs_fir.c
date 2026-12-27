/* Figures of docs/theory/02-fir-windowing.md. */
#include "../src/fir.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>

enum { N = 1601 };

static const char *COLORS[4] = {"#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"};

static int response(void)
{
    enum { M = 100 };
    static double h[M + 1], f[N], db[WINDOW_KINDS][N];
    Series s[WINDOW_KINDS];
    for (int w = 0; w < WINDOW_KINDS; w++) {
        if (fir_lowpass((WindowKind)w, M, 0.25, h) != 0) {
            return -1;
        }
        double stop = 0;
        for (int i = 0; i < N; i++) {
            f[i] = 0.2 + 0.2 * i / (N - 1);
            double a = fabs(fir_amplitude(h, M + 1, f[i]));
            db[w][i] = 20 * log10(a > 1e-6 ? a : 1e-6);
            stop = f[i] > 0.28 && a > stop ? a : stop;
        }
        fprintf(values, "| fir-response.svg | %s window, M = 100, f_c = 0.25 | amplitude at f_c %.9f; "
                        "largest amplitude from 0.28 to 0.40: %.2f dB |\n",
                window_name((WindowKind)w), fir_amplitude(h, M + 1, 0.25), 20 * log10(stop));
        s[w] = (Series){window_name((WindowKind)w), f, db[w], N, COLORS[w], SVG_LINE};
    }
    Chart c = {"Low-pass filters of order 100 by four windows", "frequency (cycles per sample)",
               "amplitude (dB)", 0.2, 0.4, -130, 20, "cutoff", 0.25, 0};
    return svg_plot(fig_path("fir-response.svg"), &c, s, WINDOW_KINDS);
}

static int edge(void)
{
    static const int orders[3] = {40, 80, 160};
    static const char *names[3] = {"M = 40", "M = 80", "M = 160"};
    static double h[161], f[N], a[3][N];
    Series s[3];
    for (int c = 0; c < 3; c++) {
        if (fir_lowpass(WINDOW_RECTANGULAR, orders[c], 0.25, h) != 0) {
            return -1;
        }
        double top = 0;
        for (int i = 0; i < N; i++) {
            f[i] = 0.19 + 0.12 * i / (N - 1);
            a[c][i] = fir_amplitude(h, orders[c] + 1, f[i]);
            top = fmax(top, a[c][i]);
        }
        fprintf(values, "| fir-edge.svg | rectangular window, M = %d | overshoot %.5f |\n", orders[c],
                top - 1);
        s[c] = (Series){names[c], f, a[c], N, COLORS[c], SVG_LINE};
    }
    Chart c = {"The edge of the rectangular window for three orders", "frequency (cycles per sample)",
               "amplitude", 0.19, 0.31, -0.25, 1.25, "cutoff", 0.25, 6};
    return svg_plot(fig_path("fir-edge.svg"), &c, s, 3);
}

int figs_fir(void)
{
    return response() | edge();
}

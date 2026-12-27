/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * Everything is computed by the models in src/; nothing is drawn by hand. */
#include "../src/sampling.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static char dir[512];
FILE *values;

static const double FS = 1024.0, PHASE = 0.3, PI = 3.14159265358979323846;

enum { N = 1024 };

const char *fig_path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

/* The bin with the largest magnitude of the spectrum of a tone at f, or -1. */
static int largest_bin(double f)
{
    static double x[N], mag[N / 2 + 1];
    if (sample_tone(f, FS, PHASE, N, x) != 0 || spectrum(x, N, mag) != 0) {
        return -1;
    }
    int best = 0;
    for (int k = 1; k <= N / 2; k++) {
        best = mag[k] > mag[best] ? k : best;
    }
    return best;
}

/* S01: the alias frequency against the frequency of the tone, formula and measured peak. */
static int folding(void)
{
    enum { NL = 3 * N + 1, ND = 3 * N / 32 + 1 };
    static double lx[NL], ly[NL], dx[ND], dy[ND];
    for (int i = 0; i < NL; i++) {
        lx[i] = i;
        ly[i] = alias_frequency(i, FS);
    }
    int hits = 0;
    for (int i = 0; i < ND; i++) {
        int m = largest_bin(32.0 * i);
        if (m < 0) {
            return -1;
        }
        dx[i] = 32.0 * i;
        dy[i] = m * FS / N;
        hits += dy[i] == alias_frequency(dx[i], FS);
    }
    int all = 0;
    for (int f = 0; f <= 3 * N; f++) {
        int m = largest_bin(f);
        all += m >= 0 && m * FS / N == alias_frequency(f, FS);
    }
    fprintf(values, "| folding.svg | whole-hertz tones 0 to 3072 Hz, f_s = 1024 Hz, n = 1024 | "
                    "largest bin at the predicted alias for %d of 3073 tones (%d of %d drawn) |\n",
            all, hits, ND);
    fprintf(values, "| folding.svg | examples | 700 Hz -> %g Hz, 1500 Hz -> %g Hz, 2048 Hz -> %g "
                    "Hz, 2560 Hz -> %g Hz |\n",
            alias_frequency(700, FS), alias_frequency(1500, FS), alias_frequency(2048, FS),
            alias_frequency(2560, FS));
    Series s[2] = {{"|f - k f_s|", lx, ly, NL, "#1f77b4", SVG_LINE},
                   {"largest bin of the spectrum", dx, dy, ND, "#d62728", SVG_DOTS}};
    Chart ch = {"Apparent frequency against the frequency of the tone", "tone frequency f (Hz)",
                "alias frequency (Hz)", 0, 3072, 0, 768, "f_s / 2", 512, 6};
    return svg_plot(fig_path("folding.svg"), &ch, s, 2);
}

/* S02: a 9 Hz tone and its 1 Hz alias, and the samples at 10 Hz on both. */
static int samples(void)
{
    enum { NF = 1001, NS = 11 };
    static double t[NF], a[NF], b[NF], ts[NS], xs[NS];
    if (sample_tone(9, 1000, 0, NF, a) != 0 || sample_tone(1, 1000, 0, NF, b) != 0 ||
        sample_tone(9, 10, 0, NS, xs) != 0) {
        return -1;
    }
    for (int i = 0; i < NF; i++) {
        t[i] = i / 1000.0;
    }
    double worst = 0;
    for (int i = 0; i < NS; i++) {
        ts[i] = i / 10.0;
        double d = fabs(xs[i] - b[100 * i]);
        worst = d <= worst ? worst : d;
    }
    fprintf(values, "| samples.svg | 9 Hz tone sampled at 10 Hz against the 1 Hz tone at the "
                    "same instants | largest difference %.1e |\n",
            worst);
    Series s[3] = {{"9 Hz tone", t, a, NF, "#1f77b4", SVG_LINE},
                   {"1 Hz alias", t, b, NF, "#ff7f0e", SVG_LINE},
                   {"samples at f_s = 10 Hz", ts, xs, NS, "#d62728", SVG_DOTS}};
    Chart ch = {"A 9 Hz tone and its 1 Hz alias sampled at 10 Hz", "time (s)", "x(t)", 0, 1, -2,
                3, NULL, 0, 5};
    return svg_plot(fig_path("samples.svg"), &ch, s, 3);
}

/* S03: the Hann-windowed spectrum of 700.3 Hz from the FFT and from the DFT sums. */
static int spectrum_figure(void)
{
    enum { LO = 300, HI = 350 };
    static double x[N], xw[N], mag[N / 2 + 1], fx[HI - LO + 1], fy[HI - LO + 1], dy[HI - LO + 1];
    const double f = 700.3;
    if (sample_tone(f, FS, PHASE, N, x) != 0) {
        return -1;
    }
    for (int i = 0; i < N; i++) {
        xw[i] = x[i] * 0.5 * (1 - cos(2 * PI * i / N));
    }
    if (spectrum(xw, N, mag) != 0) {
        return -1;
    }
    double worst = 0, top = 0;
    for (int k = LO; k <= HI; k++) {
        double re = 0, im = 0;
        for (int i = 0; i < N; i++) {
            int r = (int)(((long)k * i) % N);
            re += xw[i] * cos(2 * PI * r / N);
            im -= xw[i] * sin(2 * PI * r / N);
        }
        double d = hypot(re, im);
        fx[k - LO] = k * FS / N;
        fy[k - LO] = 20 * log10(mag[k]);
        dy[k - LO] = 20 * log10(d);
        worst = fmax(worst, fabs(mag[k] - d));
        top = fmax(top, d);
    }
    double peak = peak_frequency(x, N, FS), fa = alias_frequency(f, FS);
    fprintf(values, "| spectrum.svg | 700.3 Hz, Hann window, bins 300 to 350 | FFT against DFT sums "
                    "%.1e of the largest magnitude; peak_frequency %.4f Hz against the alias %.4f Hz "
                    "(%.4f bin) |\n",
            worst / top, peak, fa, fabs(peak - fa) / (FS / N));
    Series s[2] = {{"spectrum (FFT)", fx, fy, HI - LO + 1, "#1f77b4", SVG_LINE},
                   {"DFT sums", fx, dy, HI - LO + 1, "#d62728", SVG_DOTS}};
    Chart ch = {"Spectrum of a 700.3 Hz tone sampled at 1024 Hz", "frequency (Hz)",
                "level (dB)", LO, HI, -75, 50, "alias 323.7 Hz", fa, 5};
    return svg_plot(fig_path("spectrum.svg"), &ch, s, 2);
}

int main(int argc, char **argv)
{
    if (argc != 2 || strlen(argv[1]) >= sizeof dir) {
        fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
        return 2;
    }
    strcpy(dir, argv[1]);
    values = fopen(fig_path("values.md"), "w");
    if (!values) {
        perror("values.md");
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); "
                    "do not edit by hand.\n\nf_s = 1024 Hz, n = 1024 (one bin is 1 Hz), phase 0.3 "
                    "rad unless stated.\n\n| Figure | Point | Value |\n|---|---|---|\n");
    int bad = folding() | samples() | spectrum_figure() | figs_fir() | figs_iir() | figs_window() | figs_modulation() | figs_qam();
    if (fclose(values) != 0 || bad) {
        fprintf(stderr, "theory_figs: could not write every figure\n");
        return 1;
    }
    return 0;
}

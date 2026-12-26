/* Sampling and aliasing against the folding formula, the cosine identity and the DFT sums (S01-S03
 * of docs/theory/01-sampling-aliasing.md). The references are written out here, independently of
 * src/sampling.c. */
#include "../src/sampling.h"
#include "check.h"

#include <math.h>

static const double FS = 1024.0; /* Hz */
static const double PHASE = 0.3; /* rad */
static const double PI = 3.14159265358979323846;

enum { N = 1024, NOFF = 400 };

/* The larger of m and d, and NaN when either is NaN (fmax would drop it and let a NaN pass). */
static double worse(double m, double d)
{
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

/* worse keeps a NaN held in either argument, so an error seeded with NaN for a refused call stays
 * NaN after finite values are folded in. */
static void test_worse_keeps_nan(void)
{
    CHECK(isnan(worse(NAN, 1.0)));
    CHECK(isnan(worse(1.0, NAN)));
    CHECK(worse(1.0, 2.0) == 2.0);
    CHECK(worse(2.0, 1.0) == 2.0);
}

/* The folding of f into [0, fs / 2]: the remainder modulo fs, mirrored above fs / 2. */
static double fold(double f, double fs)
{
    double r = fmod(f, fs);
    return r <= fs / 2 ? r : fs - r;
}

/* The tones of S02, spread over 0 .. 3 fs and off the whole-hertz bins. */
static double off_tone(int j)
{
    return 3 * FS * (j + 0.5) / NOFF + 0.271828;
}

static void fill_nan(double *v, int n)
{
    for (int i = 0; i < n; i++) {
        v[i] = NAN;
    }
}

/* S01: the alias formula and the largest bin for every whole-hertz tone up to 3 fs. */
static void test_alias_on_bins(void)
{
    static double x[N], mag[N / 2 + 1];
    double ferr = 0;
    int compared = 0, on_bin = 0;
    for (int f = 0; f <= 3 * (int)FS; f++) {
        double want = fold(f, FS);
        ferr = worse(ferr, fabs(alias_frequency(f, FS) - want));
        fill_nan(x, N);
        fill_nan(mag, N / 2 + 1);
        int ok = sample_tone(f, FS, PHASE, N, x) == 0 && spectrum(x, N, mag) == 0;
        int best = 0;
        for (int k = 0; k <= N / 2; k++) {
            ok = ok && isfinite(mag[k]);
            best = mag[k] > mag[best] ? k : best;
        }
        compared += ok;
        on_bin += ok && best * FS / N == want;
    }
    printf("  %d of 3073 tones compared, largest bin at the alias for %d\n", compared, on_bin);
    CHECK_LE(ferr, 1e-9);
    CHECK(compared == 3073);
    CHECK(on_bin == 3073);
}

/* S02: the samples of a tone equal those of its alias with the phase sign of f - k fs. */
static void test_samples_coincide(void)
{
    static double x[N];
    double err = 0;
    int compared = 0;
    for (int j = 0; j < NOFF; j++) {
        double f = off_tone(j), fa = fold(f, FS);
        double s = f - round(f / FS) * FS >= 0 ? 1 : -1;
        fill_nan(x, N);
        int ok = sample_tone(f, FS, PHASE, N, x) == 0;
        for (int i = 0; i < N; i++) {
            ok = ok && isfinite(x[i]);
            err = worse(err, fabs(x[i] - cos(2 * PI * fa * i / FS + s * PHASE)));
        }
        compared += ok;
    }
    printf("  %d of %d tones compared\n", compared, NOFF);
    CHECK_LE(err, 1e-9);
    CHECK(compared == NOFF);
}

/* S02: the Hann-windowed, interpolated peak of a tone between bins measures its alias. */
static void test_peak_off_bins(void)
{
    static double x[N];
    double err = 0;
    int compared = 0;
    for (int j = 0; j < NOFF; j++) {
        double f = off_tone(j), fa = fold(f, FS);
        if (fa < 4 * FS / N || fa > FS / 2 - 4 * FS / N) {
            continue;
        }
        fill_nan(x, N);
        sample_tone(f, FS, PHASE, N, x);
        double got = peak_frequency(x, N, FS);
        err = worse(err, fabs(got - fa) / (FS / N));
        compared += isfinite(got) != 0;
    }
    printf("  %d tones with the alias at least 4 bins from the edges\n", compared);
    CHECK_LE(err, 0.05);
    CHECK(compared >= 380);
}

/* A reproducible uniform number in [-1, 1). */
static unsigned long long seed = 20261226ULL;
static double uniform(void)
{
    seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
    return 2 * ((double)(seed >> 11) / 9007199254740992.0) - 1;
}

/* S03: the FFT magnitudes against the DFT sums, and Parseval's theorem. */
static void test_fft_matches_dft(void)
{
    static const int sizes[] = {8, 64, 1024};
    static double x[N], mag[N / 2 + 1], c[N], s[N];
    double ferr = 0, perr = 0;
    int compared = 0;
    for (int z = 0; z < 3; z++) {
        int n = sizes[z];
        for (int i = 0; i < n; i++) {
            c[i] = cos(2 * PI * i / n);
            s[i] = sin(2 * PI * i / n);
        }
        for (int t = 0; t < 20; t++) {
            double energy = 0;
            for (int i = 0; i < n; i++) {
                x[i] = uniform();
                energy += x[i] * x[i];
            }
            fill_nan(mag, N / 2 + 1);
            int ok = spectrum(x, n, mag) == 0;
            double dft[N / 2 + 1], top = 0, err = ok ? 0 : NAN, sum = 0;
            for (int k = 0; k <= n / 2; k++) {
                double re = 0, im = 0;
                for (int i = 0; i < n; i++) {
                    int r = (int)(((long)k * i) % n);
                    re += x[i] * c[r];
                    im -= x[i] * s[r];
                }
                dft[k] = hypot(re, im);
                top = fmax(top, dft[k]);
            }
            for (int k = 0; k <= n / 2; k++) {
                ok = ok && isfinite(mag[k]);
                err = worse(err, fabs(mag[k] - dft[k]));
                sum += (k == 0 || k == n / 2 ? 1 : 2) * mag[k] * mag[k];
            }
            ferr = worse(ferr, err / top);
            perr = worse(perr, fabs(sum / n - energy) / energy);
            compared += ok;
        }
    }
    printf("  %d of 60 signals compared\n", compared);
    CHECK_LE(ferr, 1e-12);
    CHECK_LE(perr, 1e-12);
    CHECK(compared == 60);
}

/* S03: bad arguments are refused while the valid calls succeed. */
static void test_rejects_bad_input(void)
{
    static double x[N], mag[N / 2 + 1];
    int refused = 0, valid = 0;
    refused += isnan(alias_frequency(100, 0)) != 0;
    refused += isnan(alias_frequency(100, -FS)) != 0;
    refused += isnan(alias_frequency(-1, FS)) != 0;
    refused += isnan(alias_frequency(NAN, FS)) != 0;
    refused += sample_tone(100, FS, PHASE, 0, x) == -1;
    refused += sample_tone(100, 0, PHASE, N, x) == -1;
    refused += sample_tone(-1, FS, PHASE, N, x) == -1;
    refused += spectrum(x, 1, mag) == -1;
    refused += spectrum(x, 1000, mag) == -1;
    refused += isnan(peak_frequency(x, 1000, FS)) != 0;
    valid += alias_frequency(700, FS) == 324;
    valid += sample_tone(700, FS, PHASE, N, x) == 0;
    valid += spectrum(x, N, mag) == 0;
    valid += spectrum(x, 2, mag) == 0;
    valid += fabs(peak_frequency(x, N, FS) - 324) < 1e-9;
    printf("  %d of 10 bad calls refused, %d of 5 valid calls succeeded\n", refused, valid);
    CHECK(valid == 5);
    /* Refusing everything is not a model, so the refusals count only with the valid calls. */
    CHECK(refused == 10 && valid == 5);
}

int main(void)
{
    RUN(test_alias_on_bins);
    RUN(test_samples_coincide);
    RUN(test_peak_off_bins);
    RUN(test_fft_matches_dft);
    RUN(test_rejects_bad_input);
    RUN(test_worse_keeps_nan);
    CHECK_DONE();
}

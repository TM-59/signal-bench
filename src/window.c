/* Cosine-sum windows. */
#include "window.h"

#include <math.h>
#include <stddef.h>

static const double PI = 3.14159265358979323846;

static const struct {
    const char *name;
    double a[3];
} WINDOWS[WINDOW_KINDS] = {{"rectangular", {1, 0, 0}},
                           {"Hann", {0.5, 0.5, 0}},
                           {"Hamming", {0.54, 0.46, 0}},
                           {"Blackman", {0.42, 0.5, 0.08}}};

static int known(WindowKind kind)
{
    return (int)kind >= 0 && kind < WINDOW_KINDS;
}

int window_fill(WindowKind kind, int n, int periodic, double *w)
{
    if (!known(kind) || !w || n < (periodic ? 1 : 2)) {
        return -1;
    }
    const double *a = WINDOWS[kind].a;
    const int p = periodic ? n : n - 1;
    for (int i = 0; i < n; i++) {
        /* i and p - i give the same cosine, so the window is symmetric to the last bit. */
        double x = 2 * PI * (i <= p - i ? i : p - i) / p;
        w[i] = a[0] - a[1] * cos(x) + a[2] * cos(2 * x);
    }
    return 0;
}

const char *window_name(WindowKind kind)
{
    return known(kind) ? WINDOWS[kind].name : NULL;
}

double window_response(const double *w, int n, double nu)
{
    (void)w, (void)n;
    return 0 * nu;
}

double window_noise_bandwidth(const double *w, int n)
{
    (void)w;
    return 0 * n;
}

double windowed_amplitude(const double *x, const double *w, int n, double nu)
{
    (void)x, (void)w, (void)n;
    return 0 * nu;
}

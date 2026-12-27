/* Square quadrature amplitude modulation (QAM) over a channel with white Gaussian noise. */
#include "qam.h"

int qam_point(int m, int symbol, double *i, double *q)
{
    (void)m, (void)symbol, (void)i, (void)q;
    return -1;
}

int qam_decide(int m, double i, double q)
{
    (void)m, (void)i, (void)q;
    return -1;
}

int qam_simulate(int m, double esn0, long symbols, unsigned long long seed, QamCount *count)
{
    (void)m, (void)esn0, (void)symbols, (void)seed, (void)count;
    return -1;
}

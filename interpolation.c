#include "interpolation.h"

double lagrange(const double *xs, const double *ys, int n, double x)
{
    double total = 0.0;

    for (int i = 0; i < n; i++) {
        double term = ys[i];
        for (int j = 0; j < n; j++) {
            if (j == i)
                continue;
            term *= (x - xs[j]) / (xs[i] - xs[j]);
        }
        total += term;
    }
    return total;
}

#include "linear.h"

#include <math.h>

static void swap_rows(double a[LINEAR_MAX][LINEAR_MAX], double *v,
                      int r1, int r2, int n)
{
    for (int j = 0; j < n; j++) {
        double t = a[r1][j];
        a[r1][j] = a[r2][j];
        a[r2][j] = t;
    }
    double t = v[r1];
    v[r1] = v[r2];
    v[r2] = t;
}

int gauss_solve(int n, const double A[LINEAR_MAX][LINEAR_MAX],
                const double *b, double *x)
{
    double w[LINEAR_MAX][LINEAR_MAX];
    double rhs[LINEAR_MAX];

    if (n < 1 || n > LINEAR_MAX)
        return 0;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            w[i][j] = A[i][j];
        rhs[i] = b[i];
    }

    /* forward elimination with partial pivoting */
    for (int k = 0; k < n; k++) {
        int best = k;
        for (int i = k + 1; i < n; i++)
            if (fabs(w[i][k]) > fabs(w[best][k]))
                best = i;
        if (fabs(w[best][k]) < 1e-12)
            return 0;                          /* singular (or nearly so) */
        if (best != k)
            swap_rows(w, rhs, best, k, n);

        for (int i = k + 1; i < n; i++) {
            double factor = w[i][k] / w[k][k];
            for (int j = k; j < n; j++)
                w[i][j] -= factor * w[k][j];
            rhs[i] -= factor * rhs[k];
        }
    }

    /* back substitution */
    for (int i = n - 1; i >= 0; i--) {
        double sum = rhs[i];
        for (int j = i + 1; j < n; j++)
            sum -= w[i][j] * x[j];
        x[i] = sum / w[i][i];
    }
    return 1;
}

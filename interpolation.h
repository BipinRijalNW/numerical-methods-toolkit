#ifndef INTERPOLATION_H
#define INTERPOLATION_H

/* Lagrange interpolation through n points (xs[i], ys[i]).
   Returns the interpolated value at x. */
double lagrange(const double *xs, const double *ys, int n, double x);

#endif

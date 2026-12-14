#ifndef ROOTS_H
#define ROOTS_H

/* Root-finding for a function of one variable. */

typedef double (*math_func)(double);

/* Bisection: requires f(a) and f(b) to have opposite signs.
   Returns the approximate root, or NaN if the bracket is invalid
   or the tolerance is not reached within max_iter steps. */
double bisection(math_func f, double a, double b, double tol, int max_iter);

/* Newton-Raphson: iterates x1 = x0 - f(x0) / df(x0).
   Returns the approximate root, or NaN if the derivative vanishes. */
double newton_raphson(math_func f, math_func df, double x0,
                      double tol, int max_iter);

#endif

#ifndef INTEGRATION_H
#define INTEGRATION_H

#include "roots.h"          /* for math_func */

/* Composite trapezoid rule with n sub-intervals. */
double trapezoid(math_func f, double a, double b, int n);

/* Composite Simpson's rule; n is rounded up to an even number. */
double simpson(math_func f, double a, double b, int n);

#endif

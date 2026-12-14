#include "roots.h"

#include <math.h>

double bisection(math_func f, double a, double b, double tol, int max_iter)
{
    double fa = f(a), fb = f(b);

    if (fa == 0.0)
        return a;
    if (fb == 0.0)
        return b;
    if (fa * fb > 0.0)
        return NAN;                            /* not a valid bracket */

    for (int i = 0; i < max_iter; i++) {
        double mid = (a + b) / 2.0;
        double fm = f(mid);

        if (fm == 0.0 || (b - a) / 2.0 < tol)
            return mid;
        if (fa * fm < 0.0) {
            b = mid;
            fb = fm;
        } else {
            a = mid;
            fa = fm;
        }
    }
    return NAN;                                /* tolerance not reached */
}

double newton_raphson(math_func f, math_func df, double x0,
                      double tol, int max_iter)
{
    for (int i = 0; i < max_iter; i++) {
        double d = df(x0);
        if (d == 0.0)
            return NAN;                        /* derivative vanished */
        double x1 = x0 - f(x0) / d;
        if (fabs(x1 - x0) < tol)
            return x1;
        x0 = x1;
    }
    return x0;                                 /* best estimate after max_iter */
}

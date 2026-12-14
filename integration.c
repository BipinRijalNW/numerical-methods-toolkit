#include "integration.h"

double trapezoid(math_func f, double a, double b, int n)
{
    if (n < 1 || b == a)
        return 0.0;

    double h = (b - a) / n;
    double sum = f(a) + f(b);

    for (int i = 1; i < n; i++)
        sum += 2.0 * f(a + i * h);
    return sum * h / 2.0;
}

double simpson(math_func f, double a, double b, int n)
{
    if (n < 1 || b == a)
        return 0.0;
    if (n % 2 != 0)
        n++;                                  /* Simpson's rule needs an even n */

    double h = (b - a) / n;
    double sum = f(a) + f(b);

    for (int i = 1; i < n; i++) {
        double weight = (i % 2 == 0) ? 2.0 : 4.0;
        sum += weight * f(a + i * h);
    }
    return sum * h / 3.0;
}

/* Numerical Methods Toolkit - guided demo.
 * Semester III coursework project (BIT203, BIT programme, Tribhuvan University).
 */

#include <math.h>
#include <stdio.h>

#include "integration.h"
#include "interpolation.h"
#include "linear.h"
#include "roots.h"

static const double PI = 3.14159265358979323846;

/* f(x) = x^3 - x - 2: root near 1.5214 */
static double cubic(double x)
{
    return x * x * x - x - 2.0;
}

/* f(x) = x^2 - 2: root is sqrt(2) */
static double square_minus_two(double x)
{
    return x * x - 2.0;
}

static double two_x(double x)
{
    return 2.0 * x;
}

/* integrand for pi: 4 / (1 + x^2) on [0, 1] */
static double four_over(double x)
{
    return 4.0 / (1.0 + x * x);
}

int main(void)
{
    printf("=== Bisection: root of x^3 - x - 2 on [1, 2] ===\n");
    double root = bisection(cubic, 1.0, 2.0, 1e-6, 100);
    printf("root = %.6f  (check: f(root) = %.2e)\n\n", root, cubic(root));

    printf("=== Newton-Raphson: sqrt(2) from x0 = 1 ===\n");
    double sqrt2 = newton_raphson(square_minus_two, two_x, 1.0, 1e-9, 50);
    printf("root = %.9f  (true sqrt(2) = %.9f)\n\n", sqrt2, sqrt(2.0));

    printf("=== Integration of 4/(1+x^2) on [0, 1] = pi ===\n");
    printf("trapezoid, n = 1000 : %.6f\n", trapezoid(four_over, 0.0, 1.0, 1000));
    printf("simpson,    n = 1000 : %.6f\n", simpson(four_over, 0.0, 1.0, 1000));
    printf("true pi            : %.6f\n\n", PI);

    printf("=== Lagrange interpolation of sin(x) ===\n");
    double xs[4] = {0.0, PI / 6.0, PI / 3.0, PI / 2.0};
    double ys[4] = {0.0, 0.5, sqrt(3.0) / 2.0, 1.0};
    double at = 0.3;
    printf("interpolated sin(0.3) = %.6f\n", lagrange(xs, ys, 4, at));
    printf("true        sin(0.3) = %.6f\n\n", sin(at));

    printf("=== Gauss elimination: 3x3 system ===\n");
    double A[LINEAR_MAX][LINEAR_MAX] = {
        {2.0, 1.0, 1.0},
        {1.0, 3.0, 2.0},
        {1.0, 0.0, 0.0}
    };
    double b[3] = {7.0, 13.0, 1.0};        /* solution is x = 1, y = 2, z = 3 */
    double x[3];
    if (gauss_solve(3, A, b, x))
        printf("solution: x = %.3f, y = %.3f, z = %.3f\n",
               x[0], x[1], x[2]);
    else
        printf("the system is singular\n");
    return 0;
}

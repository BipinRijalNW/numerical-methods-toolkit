/* Assertion tests for the numerical routines.
 * Run: ./tests   (exits non-zero if any check fails)
 */

#include <math.h>
#include <stdio.h>

#include "integration.h"
#include "interpolation.h"
#include "linear.h"
#include "roots.h"

static const double PI = 3.14159265358979323846;

static int tests_run = 0;
static int tests_failed = 0;

#define CHECK(cond)                                                  \
    do {                                                             \
        tests_run++;                                                 \
        if (!(cond)) {                                               \
            tests_failed++;                                          \
            printf("FAIL at line %d: %s\n", __LINE__, #cond);       \
        }                                                            \
    } while (0)

static double cubic(double x)
{
    return x * x * x - x - 2.0;
}

static double square_minus_two(double x)
{
    return x * x - 2.0;
}

static double two_x(double x)
{
    return 2.0 * x;
}

static double four_over(double x)
{
    return 4.0 / (1.0 + x * x);
}

static void test_roots(void)
{
    /* true root of x^3 - x - 2 is about 1.5213797068 */
    double root = bisection(cubic, 1.0, 2.0, 1e-8, 200);
    CHECK(fabs(root - 1.5213797068) < 1e-5);
    CHECK(fabs(cubic(root)) < 1e-5);

    /* invalid bracket must give NaN */
    CHECK(isnan(bisection(cubic, 2.0, 3.0, 1e-8, 100)));

    /* Newton converges to sqrt(2) quadratically */
    double sqrt2 = newton_raphson(square_minus_two, two_x, 1.0, 1e-12, 50);
    CHECK(fabs(sqrt2 - sqrt(2.0)) < 1e-9);

    /* Newton with a zero derivative must give NaN */
    CHECK(isnan(newton_raphson(square_minus_two, two_x, 0.0, 1e-12, 50)));
}

static void test_integration(void)
{
    /* integral of 4/(1+x^2) on [0,1] is exactly pi */
    double trap = trapezoid(four_over, 0.0, 1.0, 10000);
    CHECK(fabs(trap - PI) < 1e-6);

    double simp = simpson(four_over, 0.0, 1.0, 1000);
    CHECK(fabs(simp - PI) < 1e-9);

    /* Simpson with an odd n must still work (n is rounded up) */
    double simp_odd = simpson(four_over, 0.0, 1.0, 999);
    CHECK(fabs(simp_odd - PI) < 1e-9);

    /* a degenerate interval integrates to zero */
    CHECK(trapezoid(four_over, 1.0, 1.0, 10) == 0.0);
}

static void test_interpolation(void)
{
    /* Lagrange reproduces a polynomial exactly through its points */
    double xs[3] = {0.0, 1.0, 2.0};
    double ys[3] = {0.0, 1.0, 4.0};           /* y = x^2 */
    CHECK(fabs(lagrange(xs, ys, 3, 1.5) - 2.25) < 1e-9);
    CHECK(fabs(lagrange(xs, ys, 3, 0.5) - 0.25) < 1e-9);

    /* sin interpolation with 4 nodes is close in the middle */
    double sx[4] = {0.0, PI / 6.0, PI / 3.0, PI / 2.0};
    double sy[4] = {0.0, 0.5, sqrt(3.0) / 2.0, 1.0};
    CHECK(fabs(lagrange(sx, sy, 4, 0.3) - sin(0.3)) < 0.01);
}

static void test_linear(void)
{
    double A[LINEAR_MAX][LINEAR_MAX] = {
        {2.0, 1.0, 1.0},
        {1.0, 3.0, 2.0},
        {1.0, 0.0, 0.0}
    };
    double b[3] = {7.0, 13.0, 1.0};           /* solution 1, 2, 3 */
    double x[3];

    CHECK(gauss_solve(3, A, b, x));
    CHECK(fabs(x[0] - 1.0) < 1e-9);
    CHECK(fabs(x[1] - 2.0) < 1e-9);
    CHECK(fabs(x[2] - 3.0) < 1e-9);

    /* a system that needs pivoting: the 0 in position (3,3) of the
       demo matrix would break naive elimination without row swaps */
    double P[LINEAR_MAX][LINEAR_MAX] = {
        {1.0, 2.0, 3.0},
        {4.0, 5.0, 6.0},
        {7.0, 8.0, 10.0}
    };
    double pb[3] = {6.0, 15.0, 25.0};         /* unique solution exists */
    double px[3];
    CHECK(gauss_solve(3, P, pb, px));
    CHECK(fabs(P[0][0] * px[0] + P[0][1] * px[1] + P[0][2] * px[2] - pb[0])
          < 1e-9);
    CHECK(fabs(P[1][0] * px[0] + P[1][1] * px[1] + P[1][2] * px[2] - pb[1])
          < 1e-9);
    CHECK(fabs(P[2][0] * px[0] + P[2][1] * px[1] + P[2][2] * px[2] - pb[2])
          < 1e-9);

    /* singular system must be rejected */
    double S[LINEAR_MAX][LINEAR_MAX] = {
        {1.0, 2.0},
        {2.0, 4.0}
    };
    double sb[2] = {1.0, 2.0};
    double sx2[2];
    CHECK(!gauss_solve(2, S, sb, sx2));
}

int main(void)
{
    test_roots();
    test_integration();
    test_interpolation();
    test_linear();

    printf("%d check(s), %d failure(s)\n", tests_run, tests_failed);
    return tests_failed != 0;
}

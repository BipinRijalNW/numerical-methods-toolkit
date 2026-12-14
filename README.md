# Numerical Methods Toolkit (C)

Classic numerical methods from my Semester III coursework (BIT203
Numerical Methods, BIT programme, Tribhuvan University), implemented in
standard C99 with a guided demo and an assertion test suite that checks
every method against known answers.

## Methods

- **Root-finding**
  - Bisection — repeatedly halves a bracket `[a, b]` where `f(a)` and
    `f(b)` have opposite signs; invalid brackets are rejected.
  - Newton-Raphson — iterates `x1 = x0 - f(x0)/f'(x0)`; detects a
    vanishing derivative.
- **Integration**
  - Composite trapezoid rule.
  - Composite Simpson's rule (odd sub-interval counts are rounded up).
- **Interpolation**
  - Lagrange interpolation through `n` points.
- **Linear systems**
  - Gauss elimination **with partial pivoting**; singular systems are
    detected and rejected.

## Build and run

    make
    ./numerical      # guided demo
    ./tests          # assertion suite; exits non-zero on any failure

## Example (from ./numerical)

    === Integration of 4/(1+x^2) on [0, 1] = pi ===
    trapezoid, n = 1000 : 3.141591
    simpson,    n = 1000 : 3.141593
    true pi            : 3.141593

    === Gauss elimination: 3x3 system ===
    solution: x = 1.000, y = 2.000, z = 3.000

## Test highlights

- Bisection finds the root of `x³ - x - 2` within `1e-5` of the true
  value; invalid brackets return NaN.
- Newton-Raphson computes `sqrt(2)` to 9 decimal places.
- Trapezoid and Simpson both approximate `pi` from the integral of
  `4/(1+x²)` — Simpson to 9 decimals.
- Lagrange reproduces a quadratic exactly and approximates `sin(0.3)`.
- Gauss solves a system that requires pivoting, and rejects a singular one.

## Code layout

- `roots.h/.c` — bisection and Newton-Raphson (function-pointer API)
- `integration.h/.c` — trapezoid and Simpson rules
- `interpolation.h/.c` — Lagrange interpolation
- `linear.h/.c` — Gauss elimination with partial pivoting
- `demo.c`, `test_numerical.c` — guided demo and assertions

Standard C99; only the C math library is used.

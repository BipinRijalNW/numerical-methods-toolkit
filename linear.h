#ifndef LINEAR_H
#define LINEAR_H

/* Linear systems solved by Gauss elimination with partial pivoting. */

#define LINEAR_MAX 10

/* Solves the n x n system A x = b.
   Returns 1 on success, 0 if the system is singular. */
int gauss_solve(int n, const double A[LINEAR_MAX][LINEAR_MAX],
                const double *b, double *x);

#endif

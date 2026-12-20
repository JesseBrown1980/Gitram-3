/* Review 63 independent positive-definiteness check (integer only, written separately from psdcheck/intchol).
   Input (stdin): int64 n, int64 cplx, then n*n int64 real parts, then (if cplx) n*n int64 imaginary parts.
   With K = 40 and tau = 2^60: build integer lower-triangular L (complex) by fixed-point Cholesky of B = A*2^K - tau*I,
   then compute E = B - L L^* exactly and require every absolute row sum (|Re|+|Im|) < tau.
   Then A*2^K = L L^* + E + tau I >= (tau - max row sum) I > 0.  Bounds asserted: |A| < 2^50, |L| < 2^62. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef __int128 I; typedef int64_t S;
static I iabs(I a) { return a < 0 ? -a : a; }
static void need(int ok, const char *m) { if (!ok) { printf("REJECT %s\n", m); exit(1); } }
static S isqrt128(I x) { need(x > 0, "pivot"); I lo = 0, hi = (I)1 << 63; while (hi - lo > 1) { I mid = (lo + hi) >> 1; if (mid * mid <= x) lo = mid; else hi = mid; } return (S)lo; }
static S rdiv(I a, I b) { I q = a / b, r = a % b; if (r < 0) { q -= 1; r += b; } if (2 * r >= b) q += 1; return (S)q; }
int main(void) {
    S n, cplx; need(fread(&n, 8, 1, stdin) == 1 && fread(&cplx, 8, 1, stdin) == 1, "header");
    S *ar = malloc(8 * n * n), *ai = calloc(n * n, 8), *lr = calloc(n * n, 8), *li = calloc(n * n, 8);
    need(fread(ar, 8, n * n, stdin) == (size_t)(n * n), "real"); if (cplx) need(fread(ai, 8, n * n, stdin) == (size_t)(n * n), "imag");
    const int K = 40; const I tau = (I)1 << 60;
    for (S i = 0; i < n; i++) for (S j = 0; j < n; j++) {
        need(ar[i*n+j] == ar[j*n+i] && ai[i*n+j] == -ai[j*n+i], "hermitian");
        need(iabs(ar[i*n+j]) < ((I)1 << 50) && iabs(ai[i*n+j]) < ((I)1 << 50), "entry bound");
    }
    for (S j = 0; j < n; j++) {               /* column j of L */
        I d = ((I)ar[j*n+j] << K) - tau;
        for (S k = 0; k < j; k++) d -= (I)lr[j*n+k] * lr[j*n+k] + (I)li[j*n+k] * li[j*n+k];
        S ljj = isqrt128(d); lr[j*n+j] = ljj;
        for (S i = j + 1; i < n; i++) {        /* L_ij = (B_ij - sum_k L_ik conj(L_jk)) / L_jj */
            I xr = (I)ar[i*n+j] << K, xi = (I)ai[i*n+j] << K;
            for (S k = 0; k < j; k++) {
                I a = lr[i*n+k], b = li[i*n+k], c = lr[j*n+k], e = li[j*n+k];
                xr -= a * c + b * e; xi -= b * c - a * e;
            }
            lr[i*n+j] = rdiv(xr, ljj); li[i*n+j] = rdiv(xi, ljj);
            need(iabs(lr[i*n+j]) < ((I)1 << 62) && iabs(li[i*n+j]) < ((I)1 << 62), "factor bound");
        }
    }
    I worst = 0;                              /* exact residual E = B - L L^*, absolute row sums */
    for (S i = 0; i < n; i++) {
        I row = 0;
        for (S j = 0; j < n; j++) {
            S m = i < j ? i : j;
            I er = ((I)ar[i*n+j] << K) - (i == j ? tau : 0), ei = (I)ai[i*n+j] << K;
            for (S k = 0; k <= m; k++) {
                I a = lr[i*n+k], b = li[i*n+k], c = lr[j*n+k], e = li[j*n+k];
                er -= a * c + b * e; ei -= b * c - a * e;
            }
            row += iabs(er) + iabs(ei);
        }
        if (row > worst) worst = row;
    }
    need(worst < tau, "residual row sum");
    int bits = 0; for (I w = worst; w > 0; w >>= 1) bits++;
    printf("PD n=%lld cplx=%lld K=%d tau=2^60 worst_row_residual<2^%d\n", (long long)n, (long long)cplx, K, bits);
    return 0;
}

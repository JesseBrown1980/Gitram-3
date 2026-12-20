/* pwr65.c - integer-only search tool (fixed-point arithmetic, no floating point anywhere).
 * Estimates lambda_max of the pencil (M_sigma(k), H0(k)) of the harmonic coefficient at a rational momentum
 * tan(k_j/2) = a_j/b_j, by power iteration on L^{-1} (M + s H) L^{-*} with an integer fixed-point Cholesky H = L L^*.
 * UNTRUSTED: it only proposes witnesses (momentum, sign pattern, Gaussian-integer vector psi). Every claim is then
 * checked exactly in Python integers (exact65.py).
 * Ternary-grid variant: b_j = -1 means k_j = 2*pi*a_j/3 (phase omega^a_j).
 * Usage: pwr65t sym_H.bin sym_OMX.bin DIV < queries
 *   query line: a1 b1 a2 b2 a3 b3 a4 b4 SIGMASK ITERS PSI   (b_j = 0 means k_j = pi; SIGMASK bit p set -> sigma_p = -1)
 *   output: "LAMBDA_MICRO <floor(1e6*estimate)>" and, if PSI=1, 240 lines "re im" of psi scaled to max 2^20. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef __int128 i128;
#ifndef HS
#define HS 2   /* fixed-point shift of H(k) and M(k); compile with gcc -O3 -march=native -DHS=2 */
#endif
#define N 240
#define NO 33
static int32_t offs[NO][4];
static int64_t *H0, *OM;
static int DIV = 1;
typedef struct { i128 r, i; } cz;
static int64_t Lr[N][N], Li[N][N];
static int64_t Hr[N][N], Hi[N][N], Mr[N][N], Mi[N][N];

static i128 iabs128(i128 x) { return x < 0 ? -x : x; }
static int64_t isqrt128(i128 x) {
    if (x <= 0) return 0;
    i128 r = 1; while (r * r < x) r <<= 1;
    i128 lo = r >> 1, hi = r;
    while (lo < hi) { i128 mid = (lo + hi + 1) >> 1; if (mid * mid <= x) lo = mid; else hi = mid - 1; }
    return (int64_t)lo;
}
static void phase(const int64_t a[4], const int64_t b[4], int o, i128 *pr, i128 *pi) {
    i128 xr = (i128)1 << 30, xi = 0;
    for (int j = 0; j < 4; j++) {
        int d = offs[o][j]; if (!d) continue;
        i128 c, s;
        if (b[j] == 0) { c = -((i128)1 << 30); s = 0; }
        else if (b[j] == -2) {   /* sixfold grid: k_j = 2 pi a_j / 6 = pi a_j / 3; phases are sixth roots of unity */
            int m = (int)(((a[j] % 6) + 6) % 6);
            i128 r3 = isqrt128((i128)3 << 58);
            i128 ct[6] = {(i128)1 << 30, (i128)1 << 29, -((i128)1 << 29), -((i128)1 << 30), -((i128)1 << 29), (i128)1 << 29};
            i128 st[6] = {0, r3, r3, 0, -r3, -r3};
            c = ct[m]; s = st[m];
        }
        else if (b[j] == -1) {   /* ternary grid: k_j = 2 pi a_j / 3, a_j in {0,1,2}; cos = -1/2, sin = +-sqrt(3)/2 */
            int m = (int)(((a[j] % 3) + 3) % 3);
            i128 r3 = isqrt128((i128)3 << 58);          /* sqrt(3) * 2^29, integer square root */
            if (m == 0) { c = (i128)1 << 30; s = 0; } else { c = -((i128)1 << 29); s = (m == 1) ? r3 : -r3; }
        }
        else {
            i128 q = (i128)a[j] * a[j] + (i128)b[j] * b[j];
            c = (((i128)b[j] * b[j] - (i128)a[j] * a[j]) << 30) / q;
            s = (((i128)2 * a[j] * b[j]) << 30) / q;
        }
        if (d < 0) s = -s;
        i128 nr = (xr * c - xi * s) >> 30, ni = (xr * s + xi * c) >> 30;
        xr = nr; xi = ni;
    }
    *pr = xr; *pi = xi;
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage\n"); return 2; }
    FILE *f = fopen(argv[1], "rb");
    if (!f || fread(offs, sizeof(int32_t), NO * 4, f) != NO * 4) return 3;
    H0 = malloc(sizeof(int64_t) * NO * N * N);
    if (fread(H0, sizeof(int64_t), (size_t)NO * N * N, f) != (size_t)NO * N * N) return 3;
    fclose(f);
    f = fopen(argv[2], "rb"); OM = malloc(sizeof(int64_t) * 6 * NO * N * N);
    if (!f || fread(OM, sizeof(int64_t), (size_t)6 * NO * N * N, f) != (size_t)6 * NO * N * N) return 3;
    fclose(f);
    DIV = atoi(argv[3]);
    int64_t a[4], b[4]; int mask, iters, wantpsi;
    static i128 sr[N][N], si[N][N];
    while (scanf("%ld %ld %ld %ld %ld %ld %ld %ld %d %d %d", &a[0], &b[0], &a[1], &b[1], &a[2], &b[2], &a[3], &b[3], &mask, &iters, &wantpsi) == 11) {
        i128 phr[NO], phi[NO];
        for (int o = 0; o < NO; o++) phase(a, b, o, &phr[o], &phi[o]);
        /* H(k) */
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
            i128 xr = 0, xi = 0;
            for (int o = 0; o < NO; o++) { int64_t h = H0[((size_t)o * N + i) * N + j]; if (h) { xr += phr[o] * h; xi += phi[o] * h; } }
            Hr[i][j] = (int64_t)(xr >> HS); Hi[i][j] = (int64_t)(xi >> HS);
        }
        /* M_sigma(k) = sum_p sigma_p * (-(i/2)) * sum_o phase_o OM[p][o]  ->  (S.i/2, -S.r/2) */
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) { sr[i][j] = 0; si[i][j] = 0; }
        for (int p = 0; p < 6; p++) {
            int sg = (mask >> p) & 1 ? -1 : 1;
            for (int o = 0; o < NO; o++) {
                const int64_t *blk = OM + ((size_t)p * NO + o) * N * N;
                for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
                    int64_t w = blk[i * N + j]; if (!w) continue;
                    sr[i][j] += sg * phr[o] * w; si[i][j] += sg * phi[o] * w;
                }
            }
        }
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
            Mr[i][j] = (int64_t)((si[i][j] >> (HS + 1)) / DIV); Mi[i][j] = (int64_t)((-sr[i][j] >> (HS + 1)) / DIV);
        }
        /* hermitize */
        for (int i = 0; i < N; i++) for (int j = i; j < N; j++) {
            int64_t r1 = (Hr[i][j] + Hr[j][i]) / 2, i1 = (Hi[i][j] - Hi[j][i]) / 2;
            Hr[i][j] = r1; Hi[i][j] = i1; Hr[j][i] = r1; Hi[j][i] = -i1;
            r1 = (Mr[i][j] + Mr[j][i]) / 2; i1 = (Mi[i][j] - Mi[j][i]) / 2;
            Mr[i][j] = r1; Mi[i][j] = i1; Mr[j][i] = r1; Mi[j][i] = -i1;
        }
        /* fixed-point Cholesky H = L L^* (L lower, real positive diagonal) */
        int ok = 1;
        for (int j = 0; j < N && ok; j++) {
            i128 d = Hr[j][j];
            for (int k = 0; k < j; k++) d -= (i128)Lr[j][k] * Lr[j][k] + (i128)Li[j][k] * Li[j][k];
            if (d <= 0) { ok = 0; break; }
            Lr[j][j] = isqrt128(d); Li[j][j] = 0;
            for (int i = j + 1; i < N; i++) {
                i128 tr = Hr[i][j], ti = Hi[i][j];
                for (int k = 0; k < j; k++) {  /* L_ik * conj(L_jk) */
                    tr -= (i128)Lr[i][k] * Lr[j][k] + (i128)Li[i][k] * Li[j][k];
                    ti -= (i128)Li[i][k] * Lr[j][k] - (i128)Lr[i][k] * Li[j][k];
                }
                Lr[i][j] = (int64_t)(tr / Lr[j][j]); Li[i][j] = (int64_t)(ti / Lr[j][j]);
            }
        }
        if (!ok) { printf("CHOLESKY_FAIL\n"); fflush(stdout); continue; }
        /* power iteration on A + s I, A = L^{-1} M L^{-*}; vectors as i128, max |component| ~ 2^62 */
        static cz y[N], z[N], w[N], u[N];
        uint64_t seed = 88172645463325252ULL;
        for (int i = 0; i < N; i++) {
            seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17;
            y[i].r = (i128)(int64_t)(seed >> 4) >> 2; seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17;
            y[i].i = (i128)(int64_t)(seed >> 4) >> 2;
        }
        const int SHIFT = 8;
        i128 lam_micro = 0;
        for (int it = 0; it <= iters; it++) {
            /* normalize y to max ~2^62 */
            i128 mx = 1;
            for (int i = 0; i < N; i++) { if (iabs128(y[i].r) > mx) mx = iabs128(y[i].r); if (iabs128(y[i].i) > mx) mx = iabs128(y[i].i); }
            while (mx > ((i128)1 << 62)) { for (int i = 0; i < N; i++) { y[i].r >>= 1; y[i].i >>= 1; } mx >>= 1; }
            while (mx < ((i128)1 << 61)) { for (int i = 0; i < N; i++) { y[i].r <<= 1; y[i].i <<= 1; } mx <<= 1; }
            /* z = L^{-*} y  (upper triangular solve with conj(L)^T) */
            for (int i = N - 1; i >= 0; i--) {
                i128 tr = y[i].r, ti = y[i].i;
                for (int j = i + 1; j < N; j++) {  /* conj(L_ji) * z_j */
                    tr -= (i128)Lr[j][i] * z[j].r + (i128)Li[j][i] * z[j].i;
                    ti -= (i128)Lr[j][i] * z[j].i - (i128)Li[j][i] * z[j].r;
                }
                z[i].r = tr / Lr[i][i]; z[i].i = ti / Lr[i][i];
            }
            if (it == iters) break;
            /* w = M z */
            for (int i = 0; i < N; i++) {
                i128 tr = 0, ti = 0;
                for (int j = 0; j < N; j++) {
                    tr += (i128)Mr[i][j] * z[j].r - (i128)Mi[i][j] * z[j].i;
                    ti += (i128)Mr[i][j] * z[j].i + (i128)Mi[i][j] * z[j].r;
                }
                w[i].r = tr; w[i].i = ti;
            }
            /* u = L^{-1} w (lower triangular) */
            for (int i = 0; i < N; i++) {
                i128 tr = w[i].r, ti = w[i].i;
                for (int j = 0; j < i; j++) {
                    tr -= (i128)Lr[i][j] * u[j].r - (i128)Li[i][j] * u[j].i;
                    ti -= (i128)Lr[i][j] * u[j].i + (i128)Li[i][j] * u[j].r;
                }
                u[i].r = tr / Lr[i][i]; u[i].i = ti / Lr[i][i];
            }
            /* Rayleigh estimate with y scaled to ~2^45: lambda = Re(y^* u) / (y^* y) */
            if (it == iters - 1) {
                i128 num = 0, den = 0;
                for (int i = 0; i < N; i++) {
                    i128 yr = y[i].r >> 17, yi = y[i].i >> 17, ur = u[i].r >> 17, ui = u[i].i >> 17;
                    num += yr * ur + yi * ui; den += yr * yr + yi * yi;
                }
                lam_micro = (num * 1000000) / den;
            }
            for (int i = 0; i < N; i++) { y[i].r = u[i].r + SHIFT * y[i].r; y[i].i = u[i].i + SHIFT * y[i].i; }
        }
        printf("LAMBDA_MICRO %lld\n", (long long)lam_micro);
        if (wantpsi) {
            i128 mx = 1;
            for (int i = 0; i < N; i++) { if (iabs128(z[i].r) > mx) mx = iabs128(z[i].r); if (iabs128(z[i].i) > mx) mx = iabs128(z[i].i); }
            for (int i = 0; i < N; i++) {
                long long pr = (long long)((z[i].r * ((i128)1 << 20)) / mx), pim = (long long)((z[i].i * ((i128)1 << 20)) / mx);
                printf("%lld %lld\n", pr, pim);
            }
        }
        fflush(stdout);
    }
    return 0;
}

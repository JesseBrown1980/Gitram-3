/* Review 55: exact integer positive-definiteness check (no floating point).
   Input (binary, little endian): int64 n, int64 cplx (0/1), int64 k, int64 dshift,
     then A (n*n int64, or 2*n*n for complex: real block then imaginary block), then F (same layout, lower triangular factor).
   Checks, with E = A*2^(2k) - 2^dshift * I - F F^*  (all in __int128, exact):
     max_i sum_j (|Re E_ij| + |Im E_ij|)  <  2^dshift.
   If it holds, A*2^(2k) = F F^* + 2^dshift I + E  >=  (2^dshift - rowsum) I > 0, so A is positive definite.
   Also checks that A is Hermitian (A_ij = conj A_ji) exactly.  Prints PASS/FAIL and the margin ratio. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef __int128 i128;
static i128 iabs(i128 x){ return x < 0 ? -x : x; }
int main(int argc, char **argv){
  if(argc < 2){ fprintf(stderr, "usage: psdcheck file\n"); return 2; }
  FILE *f = fopen(argv[1], "rb"); if(!f){ perror("open"); return 2; }
  int64_t hdr[4]; if(fread(hdr, 8, 4, f) != 4) return 2;
  int64_t n = hdr[0], cplx = hdr[1], k = hdr[2], ds = hdr[3];
  size_t nn = (size_t)n * n, m = cplx ? 2 * nn : nn;
  int64_t *A = malloc(m * 8), *F = malloc(m * 8);
  if(fread(A, 8, m, f) != m || fread(F, 8, m, f) != m){ fprintf(stderr, "short read\n"); return 2; }
  fclose(f);
  const int64_t *Ar = A, *Ai = cplx ? A + nn : NULL, *Fr = F, *Fi = cplx ? F + nn : NULL;
  /* Hermitian check */
  for(int64_t i = 0; i < n; i++) for(int64_t j = 0; j < n; j++){
    if(Ar[i*n+j] != Ar[j*n+i]){ printf("FAIL|not_symmetric|%lld|%lld\n", (long long)i, (long long)j); return 1; }
    if(cplx && Ai[i*n+j] != -Ai[j*n+i]){ printf("FAIL|not_hermitian|%lld|%lld\n", (long long)i, (long long)j); return 1; }
  }
  /* F must be lower triangular */
  for(int64_t i = 0; i < n; i++) for(int64_t j = i + 1; j < n; j++)
    if(Fr[i*n+j] != 0 || (cplx && Fi[i*n+j] != 0)){ printf("FAIL|factor_not_lower\n"); return 1; }
  i128 thr = ((i128)1) << ds, worst = 0;
  for(int64_t i = 0; i < n; i++){
    i128 rs = 0;
    for(int64_t j = 0; j < n; j++){
      int64_t lim = i < j ? i : j;
      i128 sr = 0, si = 0;
      for(int64_t l = 0; l <= lim; l++){
        i128 a = Fr[i*n+l], b = cplx ? Fi[i*n+l] : 0, c = Fr[j*n+l], d = cplx ? Fi[j*n+l] : 0;
        sr += a * c + b * d;          /* (a+ib)(c-id) */
        si += b * c - a * d;
      }
      i128 er = (((i128)Ar[i*n+j]) << (2*k)) - sr - (i == j ? thr : 0);
      i128 ei = cplx ? ((((i128)Ai[i*n+j]) << (2*k)) - si) : 0;
      rs += iabs(er) + iabs(ei);
    }
    if(rs > worst) worst = rs;
    if(rs >= thr){ printf("FAIL|row %lld residual row sum not below 2^%lld\n", (long long)i, (long long)ds); return 1; }
  }
  /* report worst/threshold as a ratio in units of 1e-6, integer only */
  i128 ratio = (worst * 1000000) / thr;
  printf("PASS|n=%lld|complex=%lld|k=%lld|shift=2^%lld|max_row_residual/threshold=%lld.%06lld\n", (long long)n, (long long)cplx,
         (long long)k, (long long)ds, (long long)(ratio / 1000000), (long long)(ratio % 1000000));
  return 0;
}

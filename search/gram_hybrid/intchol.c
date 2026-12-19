/* Review 55: integer-only witness generator (no floating point anywhere).
   Fixed-point Cholesky of B = A*2^(2k) - 2^dshift*I in __int128:
     F_jj = isqrt(B_jj - sum_{l<j} |F_jl|^2),   F_ij = round((B_ij - sum_{l<j} F_il conj(F_jl)) / F_jj).
   Input file: int64 n, cplx, k, dshift, then A (real block, then imaginary block if cplx).
   Output file: the same header and A, followed by the integer factor F (psdcheck input format).
   Exits 1 if a pivot is not positive (A is not positive definite at this margin). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef __int128 i128;
static i128 isqrt128(i128 d){            /* floor(sqrt(d)) for d >= 0, integer Newton iteration */
  if(d < 2) return d;
  int bits = 0; i128 t = d; while(t){ bits++; t >>= 1; }
  i128 x = ((i128)1) << ((bits + 1) / 2);
  for(;;){ i128 y = (x + d / x) / 2; if(y >= x) break; x = y; }
  while(x * x > d) x--; while((x + 1) * (x + 1) <= d) x++;
  return x;
}
static i128 rdiv(i128 a, i128 b){        /* nearest-integer division, b > 0 */
  return a >= 0 ? (a + b / 2) / b : -((-a + b / 2) / b);
}
int main(int argc, char **argv){
  if(argc < 3){ fprintf(stderr, "usage: intchol in out\n"); return 2; }
  FILE *f = fopen(argv[1], "rb"); if(!f){ perror("open"); return 2; }
  int64_t hdr[4]; if(fread(hdr, 8, 4, f) != 4) return 2;
  int64_t n = hdr[0], cplx = hdr[1], k = hdr[2], ds = hdr[3];
  size_t nn = (size_t)n * n, m = cplx ? 2 * nn : nn;
  int64_t *A = malloc(m * 8); if(fread(A, 8, m, f) != m) return 2; fclose(f);
  int64_t *F = calloc(m, 8);
  const int64_t *Ar = A, *Ai = cplx ? A + nn : NULL; int64_t *Fr = F, *Fi = cplx ? F + nn : NULL;
  i128 sh = ((i128)1) << ds;
  for(int64_t j = 0; j < n; j++){
    i128 d = (((i128)Ar[j*n+j]) << (2*k)) - sh;
    for(int64_t l = 0; l < j; l++){ i128 a = Fr[j*n+l], b = cplx ? Fi[j*n+l] : 0; d -= a*a + b*b; }
    if(d <= 0){ printf("FAIL|pivot %lld not positive\n", (long long)j); return 1; }
    i128 p = isqrt128(d);
    if(p > (i128)INT64_MAX){ printf("FAIL|overflow\n"); return 1; }
    Fr[j*n+j] = (int64_t)p;
    for(int64_t i = j + 1; i < n; i++){
      i128 sr = ((i128)Ar[i*n+j]) << (2*k), si = cplx ? (((i128)Ai[i*n+j]) << (2*k)) : 0;
      for(int64_t l = 0; l < j; l++){
        i128 a = Fr[i*n+l], b = cplx ? Fi[i*n+l] : 0, c = Fr[j*n+l], e = cplx ? Fi[j*n+l] : 0;
        sr -= a*c + b*e; si -= b*c - a*e;            /* (a+ib)(c-ie) */
      }
      Fr[i*n+j] = (int64_t)rdiv(sr, p); if(cplx) Fi[i*n+j] = (int64_t)rdiv(si, p);
    }
  }
  FILE *g = fopen(argv[2], "wb"); fwrite(hdr, 8, 4, g); fwrite(A, 8, m, g); fwrite(F, 8, m, g); fclose(g);
  printf("OK|n=%lld|complex=%lld\n", (long long)n, (long long)cplx);
  return 0;
}

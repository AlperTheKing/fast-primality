// Independent baseline measurement: unit (mpz_powm, full-width base, exponent (N-1)/2), FLINT fmpz_is_probabprime,
// GMP mpz_probab_prime_p(n,24), on corpus inputs. Interleaved, 16 stack offsets, min and median cycles.
#define _DARWIN_C_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <libproc.h>
#include <unistd.h>
#include <gmp.h>
#include <flint/fmpz.h>
static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
typedef struct { mpz_t n, e, b, r; fmpz_t f; int verdict; } ctx_t;
static void m_unit(ctx_t *c){ mpz_powm(c->r, c->b, c->e, c->n); }
static void m_flint(ctx_t *c){ c->verdict = fmpz_is_probabprime(c->f); }
static void m_gmp24(ctx_t *c){ c->verdict = mpz_probab_prime_p(c->n, 24); }
typedef void (*fn_t)(ctx_t*);
__attribute__((noinline)) static uint64_t leaf(fn_t f, ctx_t *c, volatile unsigned char *pad){ uint64_t a=cyc(); f(c); uint64_t b=cyc(); pad[0]^=1; return b-a; }
__attribute__((noinline)) static uint64_t at_offset(size_t off, fn_t f, ctx_t *c){ volatile unsigned char pad[off+64]; pad[0]=0; pad[off+63]=1; return leaf(f,c,pad); }
static int cmpu(const void*a,const void*b){ uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b; return x<y?-1:x>y; }
int main(int argc, char **argv){
  int reps = argc > 2 ? atoi(argv[2]) : 3;
  FILE *fl = fopen(argv[1], "r"); char path[4096];
  printf("file,bits,unit_min,unit_med,flint_min,flint_med,gmp24_min,gmp24_med,flint_units_min,gmp24_units_min,flint_units_med,gmp24_units_med,verdicts\n");
  while (fgets(path, sizeof path, fl)) {
    path[strcspn(path, "\n")] = 0; if (!path[0]) continue;
    FILE *f = fopen(path, "r"); char *hex = malloc(1<<16); if(!fgets(hex, 1<<16, f)) return 1; fclose(f);
    hex[strcspn(hex, "\n")] = 0;
    ctx_t c; mpz_inits(c.n, c.e, c.b, c.r, NULL); mpz_set_str(c.n, hex + 2, 16);
    mpz_sub_ui(c.e, c.n, 1); mpz_fdiv_q_2exp(c.e, c.e, 1);
    gmp_randstate_t st; gmp_randinit_default(st); gmp_randseed_ui(st, 12345); mpz_urandomm(c.b, st, c.n);
    fmpz_init(c.f); fmpz_set_mpz(c.f, c.n);
    fn_t fns[3] = {m_unit, m_flint, m_gmp24}; int nm = 3;
    int nsamp = 16 * reps; uint64_t *s[3]; for (int k=0;k<nm;k++) s[k] = malloc(8*nsamp);
    int v1=-1, v2=-1;
    for (int r = 0; r < reps; r++) for (int o = 0; o < 16; o++) for (int k = 0; k < nm; k++) {
      int kk = (k + o + r) % nm;  // rotate order
      s[kk][r*16+o] = at_offset(1024*o + 64*(r%4), fns[kk], &c);
      if (kk==1) v1=c.verdict; if (kk==2) v2=c.verdict;
    }
    double mn[3], md[3];
    for (int k=0;k<nm;k++){ qsort(s[k], nsamp, 8, cmpu); mn[k]=s[k][0]; md[k]=s[k][nsamp/2]; }
    printf("%s,%zu,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.3f,%.3f,%.3f,%.3f,%d/%d\n", path, mpz_sizeinbase(c.n,2), mn[0],md[0],mn[1],md[1],mn[2],md[2],
      mn[1]/mn[0], mn[2]/mn[0], md[1]/md[0], md[2]/md[0], v1, v2);
    fflush(stdout);
  }
  return 0;
}

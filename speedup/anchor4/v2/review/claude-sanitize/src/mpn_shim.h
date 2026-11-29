/* mpn_shim.h -- checked wrappers of the mpn functions used by the kernel and by a4v2.c.

   libgmp is not instrumented, so AddressSanitizer does not see an out-of-range limb that
   is read or written inside mpn_copyi, mpn_mul_n, mpn_addmul_1, ...  These wrappers run in
   instrumented code and, before every call,
     BOUNDS   ask ASan's shadow whether the whole operand {p, n} is addressable
     OVERLAP  check the overlap rule that the GMP manual states for the function
     SIZE     check n >= 1 (shift counts, divisors)
     EXACT    check that mpn_divexact_1 is called with an exact division
   CONTRACT reports come from SHIM_CONTRACT lines added to the kernel copy and to the
   program copy by mk_variants.py (residues below n, word factors below 2^32, documented
   "r != x" conditions, scratch that must not alias an operand).

   Included right after <gmp.h> in src/sqft3_fast_sep.c when A4_MPN_SHIM is defined. */
#include <sanitizer/asan_interface.h>
#include <sanitizer/common_interface_defs.h>

static unsigned long shim_calls, shim_contract_fail;

static void shim_summary(void)
{
    fprintf(stderr, "MPN-SHIM summary: checked_calls=%lu contract_failures=%lu\n", shim_calls, shim_contract_fail);
}
__attribute__((constructor)) static void shim_init(void)
{
    atexit(shim_summary);
}

static void shim_fatal(const char *kind, const char *fn, const char *msg)
{
    fprintf(stderr, "MPN-SHIM %s in %s: %s\n", kind, fn, msg);
    __sanitizer_print_stack_trace();
    abort();
}

static void shim_contract(const char *fn, const char *msg)
{
    shim_contract_fail++;
    if (shim_contract_fail <= 8) {
        fprintf(stderr, "MPN-SHIM CONTRACT in %s: %s\n", fn, msg);
        __sanitizer_print_stack_trace();
    }
}
#define SHIM_CONTRACT(cond, msg) \
    do { \
        if (!(cond)) \
            shim_contract(__func__, msg); \
    } while (0)

static inline void shim_region(const char *fn, const void *p, mp_size_t n, int write)
{
    shim_calls++;
    if (n < 1)
        shim_fatal("SIZE", fn, "size argument below 1");
    void *bad = __asan_region_is_poisoned((void *)(uintptr_t)p, (size_t)n * sizeof(mp_limb_t));
    if (bad) {
        fprintf(stderr, "MPN-SHIM BOUNDS in %s: %s operand %p of %ld limbs reaches the poisoned byte %p\n", fn,
                write ? "written" : "read", p, (long)n, bad);
        volatile unsigned char c = *(volatile unsigned char *)bad; /* a real access: ASan describes it */
        (void)c;
        abort();
    }
}

static inline int shim_overlap(const void *a, mp_size_t an, const void *b, mp_size_t bn)
{
    uintptr_t x = (uintptr_t)a, y = (uintptr_t)b;
    return x < y + (uintptr_t)bn * sizeof(mp_limb_t) && y < x + (uintptr_t)an * sizeof(mp_limb_t);
}

/* the destination is the source itself or completely separate from it */
static inline void shim_same_or_sep(const char *fn, mp_srcptr r, mp_size_t rn, mp_srcptr s, mp_size_t sn)
{
    if (r != s && shim_overlap(r, rn, s, sn))
        shim_fatal("OVERLAP", fn, "destination partly overlaps a source");
}

/* no overlap at all */
static inline void shim_sep(const char *fn, mp_srcptr r, mp_size_t rn, mp_srcptr s, mp_size_t sn)
{
    if (shim_overlap(r, rn, s, sn))
        shim_fatal("OVERLAP", fn, "destination overlaps a source");
}

/* overlap allowed when the destination is not above the source */
static inline void shim_le(const char *fn, mp_srcptr r, mp_size_t rn, mp_srcptr s, mp_size_t sn)
{
    if (shim_overlap(r, rn, s, sn) && (uintptr_t)r > (uintptr_t)s)
        shim_fatal("OVERLAP", fn, "destination overlaps the source from above");
}

static inline mp_limb_t shim_add_n(mp_ptr r, mp_srcptr a, mp_srcptr b, mp_size_t n)
{
    shim_region("mpn_add_n", r, n, 1);
    shim_region("mpn_add_n", a, n, 0);
    shim_region("mpn_add_n", b, n, 0);
    shim_same_or_sep("mpn_add_n", r, n, a, n);
    shim_same_or_sep("mpn_add_n", r, n, b, n);
    return mpn_add_n(r, a, b, n);
}

static inline mp_limb_t shim_sub_n(mp_ptr r, mp_srcptr a, mp_srcptr b, mp_size_t n)
{
    shim_region("mpn_sub_n", r, n, 1);
    shim_region("mpn_sub_n", a, n, 0);
    shim_region("mpn_sub_n", b, n, 0);
    shim_same_or_sep("mpn_sub_n", r, n, a, n);
    shim_same_or_sep("mpn_sub_n", r, n, b, n);
    return mpn_sub_n(r, a, b, n);
}

static inline mp_limb_t shim_mul_1(mp_ptr r, mp_srcptr a, mp_size_t n, mp_limb_t c)
{
    shim_region("mpn_mul_1", r, n, 1);
    shim_region("mpn_mul_1", a, n, 0);
    shim_le("mpn_mul_1", r, n, a, n);
    return mpn_mul_1(r, a, n, c);
}

static inline mp_limb_t shim_addmul_1(mp_ptr r, mp_srcptr a, mp_size_t n, mp_limb_t c)
{
    shim_region("mpn_addmul_1", r, n, 1);
    shim_region("mpn_addmul_1", a, n, 0);
    shim_le("mpn_addmul_1", r, n, a, n);
    return mpn_addmul_1(r, a, n, c);
}

static inline mp_limb_t shim_submul_1(mp_ptr r, mp_srcptr a, mp_size_t n, mp_limb_t c)
{
    shim_region("mpn_submul_1", r, n, 1);
    shim_region("mpn_submul_1", a, n, 0);
    shim_le("mpn_submul_1", r, n, a, n);
    return mpn_submul_1(r, a, n, c);
}

static inline void shim_mul_n(mp_ptr r, mp_srcptr a, mp_srcptr b, mp_size_t n)
{
    shim_region("mpn_mul_n", r, 2 * n, 1);
    shim_region("mpn_mul_n", a, n, 0);
    shim_region("mpn_mul_n", b, n, 0);
    shim_sep("mpn_mul_n", r, 2 * n, a, n);
    shim_sep("mpn_mul_n", r, 2 * n, b, n);
    mpn_mul_n(r, a, b, n);
}

static inline void shim_sqr(mp_ptr r, mp_srcptr a, mp_size_t n)
{
    shim_region("mpn_sqr", r, 2 * n, 1);
    shim_region("mpn_sqr", a, n, 0);
    shim_sep("mpn_sqr", r, 2 * n, a, n);
    mpn_sqr(r, a, n);
}

static inline mp_limb_t shim_rshift(mp_ptr r, mp_srcptr a, mp_size_t n, unsigned cnt)
{
    shim_region("mpn_rshift", r, n, 1);
    shim_region("mpn_rshift", a, n, 0);
    shim_le("mpn_rshift", r, n, a, n);
    if (cnt < 1 || cnt > 63)
        shim_fatal("SIZE", "mpn_rshift", "shift count outside 1..63");
    return mpn_rshift(r, a, n, cnt);
}

static inline void shim_copyi(mp_ptr r, mp_srcptr a, mp_size_t n)
{
    shim_region("mpn_copyi", r, n, 1);
    shim_region("mpn_copyi", a, n, 0);
    shim_le("mpn_copyi", r, n, a, n);
    mpn_copyi(r, a, n);
}

static inline void shim_zero(mp_ptr r, mp_size_t n)
{
    shim_region("mpn_zero", r, n, 1);
    mpn_zero(r, n);
}

static inline int shim_cmp(mp_srcptr a, mp_srcptr b, mp_size_t n)
{
    shim_region("mpn_cmp", a, n, 0);
    shim_region("mpn_cmp", b, n, 0);
    return mpn_cmp(a, b, n);
}

static inline int shim_zero_p(mp_srcptr a, mp_size_t n)
{
    shim_region("mpn_zero_p", a, n, 0);
    return mpn_zero_p(a, n);
}

static inline mp_limb_t shim_mod_1(mp_srcptr a, mp_size_t n, mp_limb_t d)
{
    shim_region("mpn_mod_1", a, n, 0);
    if (d == 0)
        shim_fatal("SIZE", "mpn_mod_1", "divisor 0");
    return mpn_mod_1(a, n, d);
}

static inline void shim_divexact_1(mp_ptr r, mp_srcptr a, mp_size_t n, mp_limb_t d)
{
    shim_region("mpn_divexact_1", r, n, 1);
    shim_region("mpn_divexact_1", a, n, 0);
    shim_same_or_sep("mpn_divexact_1", r, n, a, n);
    if (d == 0)
        shim_fatal("SIZE", "mpn_divexact_1", "divisor 0");
    if (mpn_mod_1(a, n, d) != 0)
        shim_fatal("EXACT", "mpn_divexact_1", "the division is not exact");
    mpn_divexact_1(r, a, n, d);
}

#undef mpn_add_n
#undef mpn_sub_n
#undef mpn_mul_1
#undef mpn_addmul_1
#undef mpn_submul_1
#undef mpn_mul_n
#undef mpn_sqr
#undef mpn_rshift
#undef mpn_copyi
#undef mpn_zero
#undef mpn_cmp
#undef mpn_zero_p
#undef mpn_mod_1
#undef mpn_divexact_1
#define mpn_add_n shim_add_n
#define mpn_sub_n shim_sub_n
#define mpn_mul_1 shim_mul_1
#define mpn_addmul_1 shim_addmul_1
#define mpn_submul_1 shim_submul_1
#define mpn_mul_n shim_mul_n
#define mpn_sqr shim_sqr
#define mpn_rshift shim_rshift
#define mpn_copyi shim_copyi
#define mpn_zero shim_zero
#define mpn_cmp shim_cmp
#define mpn_zero_p shim_zero_p
#define mpn_mod_1 shim_mod_1
#define mpn_divexact_1 shim_divexact_1

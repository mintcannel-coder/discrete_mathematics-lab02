#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct {
    uint32_t prime;
    unsigned int degree;
} PrimePower;

typedef struct {
    PrimePower *items;
    size_t size;
    size_t capacity;
} Factorization;

static void factorization_free(Factorization *f) {
    free(f->items);
    f->items = NULL;
    f->size = f->capacity = 0;
}

static int factorization_push(Factorization *f, uint32_t p, unsigned int degree) {
    if (f->size == f->capacity) {
        size_t new_capacity = f->capacity ? 2 * f->capacity : 4;
        if (new_capacity < f->capacity || new_capacity > SIZE_MAX / sizeof(*f->items)) return 0;
        PrimePower *tmp = realloc(f->items, new_capacity * sizeof(*f->items));
        if (!tmp) return 0;
        f->items = tmp;
        f->capacity = new_capacity;
    }
    f->items[f->size++] = (PrimePower){ p, degree };
    return 1;
}

static int factorize(uint32_t n, Factorization *out) {
    if (n == 0 || !out) return 0;
    *out = (Factorization){0};
    uint32_t rest = n;
    unsigned int exp = 0;
    while (rest % 2u == 0u) { rest /= 2u; ++exp; }
    if (exp && !factorization_push(out, 2u, exp)) goto fail;
    for (uint32_t p = 3u; p <= rest / p; p += 2u) {
        exp = 0;
        while (rest % p == 0u) { rest /= p; ++exp; }
        if (exp && !factorization_push(out, p, exp)) goto fail;
    }
    if (rest > 1u && !factorization_push(out, rest, 1u)) goto fail;
    return 1;
fail:
    factorization_free(out);
    return 0;
}

static uint64_t gcd_u64(uint64_t a, uint64_t b) {
    while (b) { uint64_t t = a % b; a = b; b = t; }
    return a;
}

static uint64_t pow_u64(uint64_t base, unsigned int exp) {
    uint64_t result = 1u;
    while (exp) {
        if (exp & 1u) result *= base;
        exp >>= 1u;
        if (exp) base *= base;
    }
    return result;
}

typedef enum { MF_MOBIUS, MF_TAU, MF_PHI, MF_SIGMA, MF_CARMICHAEL } MultiplicativeFunction;

static uint64_t carmichael_prime_power(uint32_t p, unsigned int e) {
    if (p == 2u) {
        if (e == 1u) return 1u;
        if (e == 2u) return 2u;
        return UINT64_C(1) << (e - 2u);
    }
    return pow_u64(p, e - 1u) * (p - 1u);
}

static int64_t multiplicative_value(const Factorization *f, MultiplicativeFunction what) {
    uint64_t result = 1u;
    for (size_t i = 0; i < f->size; ++i) {
        uint32_t p = f->items[i].prime;
        unsigned int e = f->items[i].degree;
        uint64_t local = 1u;
        switch (what) {
            case MF_MOBIUS:
                if (e > 1u) return 0;
                break;
            case MF_TAU: local = (uint64_t)e + 1u; break;
            case MF_PHI: local = pow_u64(p, e - 1u) * (p - 1u); break;
            case MF_SIGMA: {
                uint64_t term = 1u;
                for (unsigned int j = 0; j < e; ++j) {
                    term *= p;
                    local += term;
                }
                break;
            }
            case MF_CARMICHAEL:
                local = carmichael_prime_power(p, e);
                result = result / gcd_u64(result, local) * local;
                continue;
        }
        result *= local;
    }
    if (what == MF_MOBIUS) return (f->size & 1u) ? -1 : 1;
    return (int64_t)result;
}

static size_t prime_divisor_count(const Factorization *f) {
    return f->size;
}

static double mangoldt(const Factorization *f) {
    if (f->size == 1u) return log((double)f->items[0].prime);
    return 0.0;
}

int main(void) {
    uint32_t n;
    printf("enter natural number n (1..4294967295): ");
    if (scanf("%" SCNu32, &n) != 1 || n == 0u) {
        fprintf(stderr, "invalid natural number.\n");
        return EXIT_FAILURE;
    }
    Factorization factors;
    if (!factorize(n, &factors)) {
        fprintf(stderr, "could not factorize n (allocation failure).\n");
        return EXIT_FAILURE;
    }
    printf("n = %" PRIu32 " = ", n);
    if (factors.size == 0u) printf("1");
    for (size_t i = 0; i < factors.size; ++i) {
        if (i) printf(" * ");
        printf("%" PRIu32 "^%u", factors.items[i].prime, factors.items[i].degree);
    }
    puts("\n multiplicative functions (computed by prime powers):");
    printf("mu(n)     = %" PRId64 "\n", multiplicative_value(&factors, MF_MOBIUS));
    printf("tau(n)    = %" PRId64 "\n", multiplicative_value(&factors, MF_TAU));
    printf("phi(n)    = %" PRId64 "\n", multiplicative_value(&factors, MF_PHI));
    printf("sigma1(n) = %" PRId64 "\n", multiplicative_value(&factors, MF_SIGMA));
    printf("lambda(n) = %" PRId64 "\n", multiplicative_value(&factors, MF_CARMICHAEL));
    puts("other arithmetic functions:");
    printf("nu(n)     = %zu\n", prime_divisor_count(&factors));
    printf("Lambda(n) = %.12g\n", mangoldt(&factors));
    factorization_free(&factors);
    return EXIT_SUCCESS;
}

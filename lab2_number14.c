#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static int64_t gcd_euclid(int64_t a, int64_t b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b != 0) {
        int64_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static int64_t extended_gcd(int64_t a, int64_t b, int64_t *x, int64_t *y) {
    int64_t old_r = a, r = b;
    int64_t old_s = 1, s = 0;
    int64_t old_t = 0, t = 1;
    while (r != 0) {
        int64_t q = old_r / r;
        int64_t next = old_r - q * r;
        old_r = r; r = next;
        next = old_s - q * s;
        old_s = s; s = next;
        next = old_t - q * t;
        old_t = t; t = next;
    }
    if (old_r < 0) { old_r = -old_r; old_s = -old_s; old_t = -old_t; }
    *x = old_s;
    *y = old_t;
    return old_r;
}

static double fast_power(double base, uint64_t exp) {
    double result = 1.0;
    while (exp != 0u) {
        if (exp & 1u) result *= base;
        base *= base;
        exp >>= 1;
    }
    return result;
}

static uint64_t add_mod(uint64_t a, uint64_t b, uint64_t modulus) {
    return (a >= modulus - b) ? a - (modulus - b) : a + b;
}

static uint64_t multiply_mod(uint64_t a, uint64_t b, uint64_t modulus) {
    uint64_t result = 0;
    a %= modulus;
    b %= modulus;
    while (b != 0u) {
        if (b & 1u) result = add_mod(result, a, modulus);
        b >>= 1;
        if (b != 0u) a = add_mod(a, a, modulus);
    }
    return result;
}

static uint64_t power_mod(uint64_t base, uint64_t exp, uint64_t modulus) {
    uint64_t result = 1u % modulus;
    base %= modulus;
    while (exp != 0u) {
        if (exp & 1u) result = multiply_mod(result, base, modulus);
        exp >>= 1;
        if (exp != 0u) base = multiply_mod(base, base, modulus);
    }
    return result;
}

static uint64_t euler_phi(uint64_t n) {
    uint64_t phi = n;
    for (uint64_t p = 2; p <= n / p; ++p) {
        if (n % p != 0u) continue;
        while (n % p == 0u) n /= p;
        phi -= phi / p;
    }
    if (n > 1u) phi -= phi / n;
    return phi;
}

static int inverse_extended(uint64_t a, uint64_t n, uint64_t *inverse) {
    if (n <= 1u || n > INT64_MAX || inverse == NULL) return 0;
    int64_t x = 0, y = 0;
    int64_t g = extended_gcd((int64_t)(a % n), (int64_t)n, &x, &y);
    if (g != 1) return 0;
    int64_t normalized = x % (int64_t)n;
    if (normalized < 0) normalized += (int64_t)n;
    *inverse = (uint64_t)normalized;
    return 1;
}

static int inverse_fast_power(uint64_t a, uint64_t n, uint64_t *inverse) {
    if (n <= 1u || n > INT64_MAX || inverse == NULL) return 0;
    if (gcd_euclid((int64_t)(a % n), (int64_t)n) != 1) return 0;
    uint64_t phi = euler_phi(n);
    *inverse = power_mod(a, phi - 1u, n);
    return multiply_mod(a, *inverse, n) == 1u;
}

static void show_inverse(uint64_t a, uint64_t n) {
    uint64_t first = 0, second = 0;
    int ok1 = inverse_extended(a, n, &first);
    int ok2 = inverse_fast_power(a, n, &second);
    printf("inverse of %" PRIu64 " modulo %" PRIu64 ": ", a, n);
    if (!ok1 || !ok2) {
        printf("does not exist (or unsupported modulus)\n");
        return;
    }
    printf("extended=%" PRIu64 ", fast exponent=%" PRIu64 ", check=%" PRIu64 "\n",
           first, second, multiply_mod(a, first, n));
}

int main(void) {
    int64_t x = 0, y = 0;
    int64_t g = extended_gcd(240, 46, &x, &y);
    printf("euclid gcd(240,46) = %" PRId64 "\n", gcd_euclid(240, 46));
    printf("extended gcd: gcd=%" PRId64 ", x=%" PRId64 ", y=%" PRId64
           ", verification: 240*x+46*y=%" PRId64 "\n", g, x, y, 240*x + 46*y);
    printf("fast power 1.5^13 = %.10g\n", fast_power(1.5, 13));
    show_inverse(3, 7);
    show_inverse(17, 3120);
    show_inverse(2, 6);
    show_inverse(5, 12);
    return EXIT_SUCCESS;
}

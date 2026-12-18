#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static int poly_degree(uint32_t p) {
    int degree = -1;
    while (p != 0u) { ++degree; p >>= 1; }
    return degree;
}

static uint32_t poly_remainder(uint32_t a, uint32_t divisor) {
    int d = poly_degree(divisor);
    if (d < 0) return a;
    while (a != 0u && poly_degree(a) >= d)
        a ^= divisor << (unsigned)(poly_degree(a) - d);
    return a;
}

static int irreducible_degree8(uint16_t m) {
    if (poly_degree(m) != 8 || !(m & 1u)) return 0;
    for (unsigned d = 1; d <= 4; ++d) {
        uint32_t first = 1u << d;
        for (uint32_t factor = first; factor < (first << 1); ++factor) {
            if (poly_remainder(m, factor) == 0u) return 0;
        }
    }
    return 1;
}

static uint8_t gf_add(uint8_t a, uint8_t b) { return (uint8_t)(a ^ b); }

static uint8_t gf_mul(uint8_t a, uint8_t b, uint16_t modulus) {
    uint16_t product = 0;
    uint16_t current = a;
    for (unsigned bit = 0; bit < 8; ++bit) {
        if ((b >> bit) & 1u) product ^= current;
        current <<= 1;
        if (current & 0x100u) current ^= modulus;
    }
    return (uint8_t)product;
}

static uint8_t gf_pow(uint8_t a, unsigned exponent, uint16_t modulus) {
    uint8_t result = 1;
    while (exponent != 0u) {
        if (exponent & 1u) result = gf_mul(result, a, modulus);
        a = gf_mul(a, a, modulus);
        exponent >>= 1;
    }
    return result;
}

static int gf_inverse(uint8_t a, uint16_t modulus, uint8_t *inverse) {
    if (a == 0u || inverse == NULL || !irreducible_degree8(modulus)) return 0;
    *inverse = gf_pow(a, 254u, modulus);
    return gf_mul(a, *inverse, modulus) == 1u;
}

static void print_poly(uint32_t p) {
    int first = 1;
    if (p == 0u) { printf("0"); return; }
    for (int d = poly_degree(p); d >= 0; --d) {
        if (!(p & (1u << (unsigned)d))) continue;
        if (!first) printf(" + ");
        if (d == 0) printf("1");
        else if (d == 1) printf("x");
        else printf("x^%d", d);
        first = 0;
    }
}

int main(void) {
    unsigned total = 0;
    printf("all irreducible monic polynomials of degree 8 over GF(2):\n");
    for (uint16_t m = 0x100u; m <= 0x1FFu; ++m) {
        if (!irreducible_degree8(m)) continue;
        printf("%2u. 0x%03X = ", ++total, (unsigned)m);
        print_poly(m);
        putchar('\n');
    }
    printf("total: %u (expected 30)\n\n", total);
    if (total != 30u) return EXIT_FAILURE;

    const uint16_t modulus = 0x11Bu;
    const uint8_t a = 0x57u;
    const uint8_t b = 0x83u;
    const uint8_t sum = gf_add(a, b);
    const uint8_t product = gf_mul(a, b, modulus);
    uint8_t inv = 0;
    printf("modulus: "); print_poly(modulus); putchar('\n');
    printf("a = "); print_poly(a); putchar('\n');
    printf("b = "); print_poly(b); putchar('\n');
    printf("a+b = "); print_poly(sum); putchar('\n');
    printf("a*b mod modulus = "); print_poly(product); putchar('\n');
    if (!gf_inverse(a, modulus, &inv)) {
        fprintf(stderr, "failed to invert a\n");
        return EXIT_FAILURE;
    }
    printf("a^(-1) = "); print_poly(inv); putchar('\n');
    printf("a*a^(-1) = "); print_poly(gf_mul(a, inv, modulus)); putchar('\n');

    for (unsigned x = 1; x < 256; ++x) {
        uint8_t inverse = 0;
        if (!gf_inverse((uint8_t)x, modulus, &inverse)) return EXIT_FAILURE;
    }
    printf("inverse verification: 255/255 nonzero elements passed.\n");
    return EXIT_SUCCESS;
}

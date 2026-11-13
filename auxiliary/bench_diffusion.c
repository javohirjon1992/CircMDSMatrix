/* Independently compiled microbenchmark; results are platform-specific.
 * Build: gcc -O3 -std=c11 -D_POSIX_C_SOURCE=200809L \
 *        -march=x86-64 -fno-lto bench_diffusion.c -o bench_diffusion
 * Run: ./bench_diffusion
 * Reports per-16-byte state transformation, after correctness verification.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <inttypes.h>

#define NOINLINE __attribute__((noinline))
#define STEPS 2000000U
#define REPS 7

static uint32_t table4[4][256] __attribute__((aligned(64)));
static uint32_t table1[256] __attribute__((aligned(64)));
static uint32_t high[16] __attribute__((aligned(64)));
static uint32_t low[16] __attribute__((aligned(64)));
static const uint8_t H[4] = {0x01, 0x02, 0xB2, 0xB0};
static volatile uint32_t sink;

static uint8_t mul_fixed(uint8_t a, uint8_t b) {
    uint16_t r = 0, t = a;
    for (unsigned j = 0; j < 8; ++j) {
        r ^= t & (uint16_t)(-(int)(b & 1));
        b >>= 1;
        t = (uint16_t)((t << 1) ^ (0x165 & (uint16_t)(-(int)((t >> 7) & 1))));
    }
    return (uint8_t)r;
}

static uint32_t packing(uint8_t a, uint8_t b, uint8_t c, uint8_t d) {
    return (uint32_t)a | ((uint32_t)b << 8) |
           ((uint32_t)c << 16) | ((uint32_t)d << 24);
}

static uint32_t permutation(uint32_t x, unsigned j) {
    switch (j) {
      case 0: return x;
      case 1: return ((x & 0x00FF00FFu) << 8) | ((x >> 8) & 0x00FF00FFu);
      case 2: return (x << 16) | (x >> 16);
      default: return __builtin_bswap32(x);
    }
}

static void initialize(void) {
    for (unsigned v = 0; v < 256; ++v) {
        for (unsigned j = 0; j < 4; ++j) {
            table4[j][v] = packing(mul_fixed(H[0 ^ j], (uint8_t)v),
                                   mul_fixed(H[1 ^ j], (uint8_t)v),
                                   mul_fixed(H[2 ^ j], (uint8_t)v),
                                   mul_fixed(H[3 ^ j], (uint8_t)v));
        }
        table1[v] = table4[0][v];
    }
    for (unsigned v = 0; v < 16; ++v) {
        high[v] = table1[v << 4];
        low[v] = table1[v];
    }
}

NOINLINE static uint32_t apply_four(uint32_t v) {
    return table4[0][(v >>  0) & 255] ^ table4[1][(v >>  8) & 255] ^
           table4[2][(v >> 16) & 255] ^ table4[3][(v >> 24) & 255];
}

NOINLINE static uint32_t apply_one(uint32_t v) {
    return table1[(v >> 0) & 255] ^
           permutation(table1[(v >> 8) & 255], 1) ^
           permutation(table1[(v >> 16) & 255], 2) ^
           permutation(table1[(v >> 24) & 255], 3);
}

static uint32_t nib(uint8_t v) {
    return high[v >> 4] ^ low[v & 15];
}

NOINLINE static uint32_t apply_nibble(uint32_t v) {
    return nib(v & 255) ^ permutation(nib((v >> 8) & 255), 1) ^
           permutation(nib((v >> 16) & 255), 2) ^
           permutation(nib((v >> 24) & 255), 3);
}

NOINLINE static uint32_t apply_tablefree(uint32_t v) {
    uint32_t y = 0;
    for (unsigned i = 0; i < 4; ++i) {
        uint8_t out = 0;
        for (unsigned j = 0; j < 4; ++j)
            out ^= mul_fixed(H[i ^ j], (v >> (8 * j)) & 255);
        y |= (uint32_t)out << (8 * i);
    }
    return y;
}

static uint64_t xorshift64(uint64_t *v) {
    uint64_t x = *v;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    return *v = x;
}

static void verify(void) {
    uint64_t rng = UINT64_C(0x1122334455667788);
    for (unsigned i = 0; i < 100000; ++i) {
        uint32_t x = (uint32_t)xorshift64(&rng);
        uint32_t a = apply_four(x), b = apply_one(x);
        uint32_t c = apply_nibble(x), d = apply_tablefree(x);
        if (!(a == b && b == c && c == d && apply_four(a) == x)) {
            fprintf(stderr, "correctness test failed: %08x\n", x);
            exit(2);
        }
    }
}

static double elapsed(const struct timespec *start, const struct timespec *end) {
    return (end->tv_sec - start->tv_sec) * 1e9 + (end->tv_nsec - start->tv_nsec);
}

static double measure(uint32_t (*fn)(uint32_t)) {
    uint32_t state[4] = {0x01234567u, 0x89ABCDEFu, 0xDEADBEEFu, 0x5A5A6969u};
    struct timespec a, b;
    for (unsigned w = 0; w < 10000; ++w)
        for (unsigned j = 0; j < 4; ++j)
            state[j] = fn(state[j] ^ (w + 3*j));
    clock_gettime(CLOCK_MONOTONIC, &a);
    for (unsigned i = 0; i < STEPS; ++i)
        for (unsigned j = 0; j < 4; ++j)
            state[j] = fn(state[j] ^ (i + 3*j));
    clock_gettime(CLOCK_MONOTONIC, &b);
    sink = state[0] ^ state[1] ^ state[2] ^ state[3];
    return elapsed(&a, &b) / STEPS;
}

int main(void) {
    initialize();
    verify();
    const char *names[] = {"four_tables", "one_table", "nibble_tables", "table_free"};
    uint32_t (*functions[])(uint32_t) = {
        apply_four, apply_one, apply_nibble, apply_tablefree};
    puts("variant,run,ns_per_16B,iterations,checksum");
    for (unsigned v = 0; v < 4; ++v) {
        for (unsigned rep = 0; rep < REPS; ++rep)
            printf("%s,%u,%.4f,%u,%08" PRIx32 "\n",
                   names[v], rep, measure(functions[v]), STEPS, sink);
    }
    fprintf(stderr, "Correctness: 100000 random columns and involution passed.\n");
    return 0;
}

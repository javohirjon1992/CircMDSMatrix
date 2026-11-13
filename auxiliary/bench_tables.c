/*
 * bench_tables.c -- software microbenchmark of table-based implementations of
 * 4x4 diffusion matrices over GF(2^8) (circulant and Hadamard families).
 *
 * Variants (identical for every matrix):
 *   four_tables   T_j[v] = v * column j, four 256-entry uint32 tables (4096 B)
 *   one_table     T_0 only (1024 B); the other columns are fixed byte
 *                 permutations of T_0 (rotation for circulant, XOR-index
 *                 permutation for Hadamard)
 *   nibble_tables two 16-entry uint32 tables for the high and low nibble of
 *                 the input byte (2 x 64 B = 128 B), aligned to 64 bytes
 *   table_free    constant-iteration shift-and-add multiplication
 * Before timing, all variants are cross-checked on 100000 pseudorandom
 * columns.  Timing: 7 repetitions of 2,000,000 iterations, each transforming
 * four dependent 32-bit columns (one 16-byte state), after a warm-up; clock
 * CLOCK_MONOTONIC; a checksum is written to a volatile sink.
 * Build: gcc -O3 -std=c11 -D_POSIX_C_SOURCE=200809L -march=x86-64 -fno-lto
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <inttypes.h>

#define NOINLINE __attribute__((noinline))
#define STEPS 2000000U
#define REPS 7

typedef struct { const char *name; unsigned poly; int had; uint8_t row[4]; } mat_t;
static const mat_t MATS[] = {
    {"AES", 0x11B, 0, {0x02, 0x03, 0x01, 0x01}},
    {"YM-C4", 0x14D, 0, {0x01, 0x01, 0x02, 0xA4}},
    {"LS16", 0x1C3, 0, {0x01, 0x01, 0x02, 0x91}},
    {"HAD-I", 0x165, 1, {0x01, 0x02, 0xB2, 0xB0}},
};

static uint32_t T4[4][256] __attribute__((aligned(64)));
static uint32_t T1[256] __attribute__((aligned(64)));
static uint32_t HI[16] __attribute__((aligned(64)));
static uint32_t LO[16] __attribute__((aligned(64)));
static unsigned POLY;
static int HAD;
static uint8_t M[4][4];
static volatile uint32_t sink;

static uint8_t mulc(uint8_t a, uint8_t b) {          /* constant-iteration multiply */
    uint16_t r = 0, t = a;
    for (unsigned j = 0; j < 8; ++j) {
        r ^= t & (uint16_t)(-(int)(b & 1));
        b >>= 1;
        t = (uint16_t)((t << 1) ^ (POLY & (uint16_t)(-(int)((t >> 7) & 1))));
    }
    return (uint8_t)r;
}

static uint32_t pack(uint8_t a, uint8_t b, uint8_t c, uint8_t d) {
    return (uint32_t)a | ((uint32_t)b << 8) | ((uint32_t)c << 16) | ((uint32_t)d << 24);
}

/* Column permutation: [T_j(v)]_i = [T_0(v)]_{(i-j) mod 4} (circulant) or
   [T_0(v)]_{i xor j} (Hadamard). Byte i of the word holds component i. */
static inline uint32_t perm(uint32_t x, unsigned j) {
    if (!HAD) {
        unsigned s = 8u * j;
        return s ? (x << s) | (x >> (32u - s)) : x;
    }
    switch (j) {
        case 0: return x;
        case 1: return ((x & 0x00FF00FFu) << 8) | ((x >> 8) & 0x00FF00FFu);
        case 2: return (x << 16) | (x >> 16);
        default: return __builtin_bswap32(x);
    }
}

static void init(const mat_t *m) {
    POLY = m->poly; HAD = m->had;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            M[i][j] = HAD ? m->row[i ^ j] : m->row[(j - i + 4) % 4];
    for (unsigned v = 0; v < 256; ++v) {
        for (unsigned j = 0; j < 4; ++j)
            T4[j][v] = pack(mulc(M[0][j], (uint8_t)v), mulc(M[1][j], (uint8_t)v),
                            mulc(M[2][j], (uint8_t)v), mulc(M[3][j], (uint8_t)v));
        T1[v] = T4[0][v];
    }
    for (unsigned v = 0; v < 16; ++v) { HI[v] = T1[v << 4]; LO[v] = T1[v]; }
}

NOINLINE static uint32_t f_four(uint32_t v) {
    return T4[0][v & 255] ^ T4[1][(v >> 8) & 255] ^ T4[2][(v >> 16) & 255] ^ T4[3][v >> 24];
}
NOINLINE static uint32_t f_one(uint32_t v) {
    return T1[v & 255] ^ perm(T1[(v >> 8) & 255], 1) ^ perm(T1[(v >> 16) & 255], 2) ^ perm(T1[v >> 24], 3);
}
static inline uint32_t nib(uint32_t b) { return HI[(b >> 4) & 15] ^ LO[b & 15]; }
NOINLINE static uint32_t f_nib(uint32_t v) {
    return nib(v & 255) ^ perm(nib((v >> 8) & 255), 1) ^ perm(nib((v >> 16) & 255), 2) ^ perm(nib(v >> 24), 3);
}
NOINLINE static uint32_t f_free(uint32_t v) {
    uint32_t y = 0;
    for (unsigned i = 0; i < 4; ++i) {
        uint8_t o = 0;
        for (unsigned j = 0; j < 4; ++j) o ^= mulc(M[i][j], (uint8_t)(v >> (8 * j)));
        y |= (uint32_t)o << (8 * i);
    }
    return y;
}

static uint64_t xs(uint64_t *s) { uint64_t x = *s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; return *s = x; }

static void verify(void) {
    uint64_t s = 0x1122334455667788ull;
    for (unsigned i = 0; i < 100000; ++i) {
        uint32_t x = (uint32_t)xs(&s);
        uint32_t a = f_four(x), b = f_one(x), c = f_nib(x), d = f_free(x);
        if (!(a == b && b == c && c == d)) { fprintf(stderr, "mismatch %08x\n", x); exit(2); }
    }
}

static double measure(uint32_t (*fn)(uint32_t)) {
    uint32_t st[4] = {0x01234567u, 0x89ABCDEFu, 0xDEADBEEFu, 0x5A5A6969u};
    struct timespec a, b;
    for (unsigned w = 0; w < 20000; ++w) for (unsigned j = 0; j < 4; ++j) st[j] = fn(st[j] ^ (w + 3 * j));
    clock_gettime(CLOCK_MONOTONIC, &a);
    for (unsigned i = 0; i < STEPS; ++i) for (unsigned j = 0; j < 4; ++j) st[j] = fn(st[j] ^ (i + 3 * j));
    clock_gettime(CLOCK_MONOTONIC, &b);
    sink = st[0] ^ st[1] ^ st[2] ^ st[3];
    return ((b.tv_sec - a.tv_sec) * 1e9 + (b.tv_nsec - a.tv_nsec)) / STEPS;
}

int main(void) {
    const char *vn[] = {"four_tables", "one_table", "nibble_tables", "table_free"};
    const unsigned bytes[] = {4096, 1024, 128, 0};
    uint32_t (*fns[])(uint32_t) = {f_four, f_one, f_nib, f_free};
    fprintf(stderr, "alignment: T4 %% 64 = %lu, T1 %% 64 = %lu, HI %% 64 = %lu, LO %% 64 = %lu\n",
            (unsigned long)((uintptr_t)T4 % 64), (unsigned long)((uintptr_t)T1 % 64),
            (unsigned long)((uintptr_t)HI % 64), (unsigned long)((uintptr_t)LO % 64));
    puts("matrix,variant,table_bytes,run,ns_per_16B,checksum");
    for (unsigned m = 0; m < sizeof MATS / sizeof MATS[0]; ++m) {
        init(&MATS[m]);
        verify();
        for (unsigned v = 0; v < 4; ++v)
            for (unsigned r = 0; r < REPS; ++r) {
                double t = measure(fns[v]);
                printf("%s,%s,%u,%u,%.4f,%08" PRIx32 "\n", MATS[m].name, vn[v], bytes[v], r, t, sink);
            }
    }
    fprintf(stderr, "all variants cross-checked on 100000 random columns per matrix\n");
    return 0;
}

/*
 * aes_like.c -- independent C implementation of AES-128 and of AES-like
 * variants in which MixColumns is replaced by another 4x4 MDS matrix over a
 * (possibly different) polynomial basis of GF(2^8).  Everything else (S-box,
 * key schedule, ShiftRows, AddRoundKey, 10 rounds, no MixColumns in the last
 * round) is unchanged.  The variants are research test objects only; they are
 * NOT AES and are not interoperable with AES-128.
 *
 * Checks performed:
 *   1. FIPS 197 Appendix B and Appendix C.1 vectors for AES-128;
 *   2. fixed vectors for every variant (key 000102..0f, pt 00112233..ff);
 *   3. N random (plaintext, key) encryption/decryption round trips per variant;
 *   4. the generic 3-round integral (balanced) property for each variant:
 *      a set of 256 plaintexts with one active byte, three rounds (the third
 *      with the linear layer), XOR of the outputs must be zero in all bytes;
 *      the analogous 4-round sum is reported as a control (expected nonzero).
 * Build: gcc -O2 -std=c11 -o aes_like aes_like.c
 */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>

typedef struct { const char *name; unsigned poly; int had; uint8_t row[4]; } variant_t;

static const variant_t VAR[] = {
    {"AES-128",   0x11B, 0, {0x02, 0x03, 0x01, 0x01}},
    {"YM-AES-C4", 0x14D, 0, {0x01, 0x01, 0x02, 0xA4}},
    {"YM-AES-C4d",0x187, 0, {0x01, 0x01, 0x04, 0xC3}},
    {"LS-AES",    0x1C3, 0, {0x01, 0x01, 0x02, 0x91}},
    {"YM-AES-C4s",0x1C3, 0, {0x01, 0x02, 0x02, 0x03}},
    {"YM-AES-I4", 0x165, 1, {0x01, 0x02, 0xB2, 0xB0}},
};
#define NV (int)(sizeof VAR / sizeof VAR[0])

static uint8_t gmul(uint8_t a, uint8_t b, unsigned poly) {
    unsigned r = 0, x = a;
    for (int i = 0; i < 8; i++) {
        if (b >> i & 1) r ^= x;
        x <<= 1;
        if (x & 0x100) x ^= poly;
    }
    return (uint8_t)r;
}

static uint8_t SBOX[256], ISBOX[256];

static void make_sbox(void) {
    for (int a = 0; a < 256; a++) {
        uint8_t inv = 0;
        if (a) for (int b = 1; b < 256; b++) if (gmul((uint8_t)a, (uint8_t)b, 0x11B) == 1) { inv = (uint8_t)b; break; }
        uint8_t s = 0x63;
        for (int i = 0; i < 8; i++) {
            int bit = (inv >> i) ^ (inv >> ((i + 4) & 7)) ^ (inv >> ((i + 5) & 7)) ^
                      (inv >> ((i + 6) & 7)) ^ (inv >> ((i + 7) & 7));
            s ^= (uint8_t)((bit & 1) << i);
        }
        SBOX[a] = s;
    }
    for (int a = 0; a < 256; a++) ISBOX[SBOX[a]] = (uint8_t)a;
}

static void expand_key(const uint8_t key[16], uint8_t rk[11][16]) {
    uint8_t w[44][4];
    memcpy(w, key, 16);
    uint8_t rcon = 1;
    for (int i = 4; i < 44; i++) {
        uint8_t t[4];
        memcpy(t, w[i - 1], 4);
        if (i % 4 == 0) {
            uint8_t u = t[0];
            t[0] = SBOX[t[1]] ^ rcon; t[1] = SBOX[t[2]]; t[2] = SBOX[t[3]]; t[3] = SBOX[u];
            rcon = gmul(rcon, 2, 0x11B);
        }
        for (int j = 0; j < 4; j++) w[i][j] = w[i - 4][j] ^ t[j];
    }
    for (int r = 0; r < 11; r++) memcpy(rk[r], w[4 * r], 16);
}

/* state byte s[r + 4c] = row r, column c (FIPS 197 input ordering) */
static void shift_rows(uint8_t s[16], int inv) {
    uint8_t t[16];
    for (int r = 0; r < 4; r++)
        for (int c = 0; c < 4; c++)
            t[r + 4 * c] = inv ? s[r + 4 * ((c - r + 4) % 4)] : s[r + 4 * ((c + r) % 4)];
    memcpy(s, t, 16);
}

static void linear(uint8_t s[16], uint8_t M[4][4], unsigned poly) {
    for (int c = 0; c < 4; c++) {
        uint8_t o[4];
        for (int r = 0; r < 4; r++) {
            uint8_t acc = 0;
            for (int j = 0; j < 4; j++) acc ^= gmul(M[r][j], s[4 * c + j], poly);
            o[r] = acc;
        }
        memcpy(s + 4 * c, o, 4);
    }
}

static void build(const variant_t *v, uint8_t M[4][4]) {
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            M[i][j] = v->had ? v->row[i ^ j] : v->row[(j - i + 4) % 4];
}

static int invert(uint8_t A[4][4], uint8_t B[4][4], unsigned poly) {
    uint8_t M[4][8];
    for (int i = 0; i < 4; i++) for (int j = 0; j < 8; j++) M[i][j] = j < 4 ? A[i][j] : (uint8_t)(j - 4 == i);
    for (int c = 0; c < 4; c++) {
        int p = -1;
        for (int r = c; r < 4; r++) if (M[r][c]) { p = r; break; }
        if (p < 0) return 0;
        for (int j = 0; j < 8; j++) { uint8_t t = M[p][j]; M[p][j] = M[c][j]; M[c][j] = t; }
        uint8_t iv = 0;
        for (int b = 1; b < 256; b++) if (gmul(M[c][c], (uint8_t)b, poly) == 1) { iv = (uint8_t)b; break; }
        for (int j = 0; j < 8; j++) M[c][j] = gmul(M[c][j], iv, poly);
        for (int r = 0; r < 4; r++) if (r != c && M[r][c]) {
            uint8_t f = M[r][c];
            for (int j = 0; j < 8; j++) M[r][j] ^= gmul(f, M[c][j], poly);
        }
    }
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) B[i][j] = M[i][j + 4];
    return 1;
}

static void encrypt_rounds(uint8_t s[16], uint8_t rk[11][16], uint8_t M[4][4], unsigned poly,
                           int rounds, int last_without_linear) {
    for (int i = 0; i < 16; i++) s[i] ^= rk[0][i];
    for (int r = 1; r <= rounds; r++) {
        for (int i = 0; i < 16; i++) s[i] = SBOX[s[i]];
        shift_rows(s, 0);
        if (!(last_without_linear && r == rounds)) linear(s, M, poly);
        for (int i = 0; i < 16; i++) s[i] ^= rk[r][i];
    }
}

static void decrypt(uint8_t s[16], uint8_t rk[11][16], uint8_t Mi[4][4], unsigned poly) {
    for (int i = 0; i < 16; i++) s[i] ^= rk[10][i];
    for (int r = 10; r >= 1; r--) {
        if (r < 10) linear(s, Mi, poly);
        shift_rows(s, 1);
        for (int i = 0; i < 16; i++) s[i] = ISBOX[s[i]];
        for (int i = 0; i < 16; i++) s[i] ^= rk[r - 1][i];
    }
}

static uint64_t st = 0x2026110800000001ull;
static uint8_t rb(void) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return (uint8_t)(st >> 24); }

static void hex(const uint8_t *b, char *out) { for (int i = 0; i < 16; i++) sprintf(out + 2 * i, "%02x", b[i]); }

static void from_hex(const char *h, uint8_t *b) { for (int i = 0; i < 16; i++) { unsigned v; sscanf(h + 2 * i, "%2x", &v); b[i] = (uint8_t)v; } }

int main(int argc, char **argv) {
    int N = argc > 1 ? atoi(argv[1]) : 10000;
    make_sbox();
    if (SBOX[0x00] != 0x63 || SBOX[0x53] != 0xED) { puts("S-box error"); return 1; }
    /* FIPS 197 vectors */
    struct { const char *k, *p, *c; } fips[] = {
        {"2b7e151628aed2a6abf7158809cf4f3c", "3243f6a8885a308d313198a2e0370734", "3925841d02dc09fbdc118597196a0b32"},
        {"000102030405060708090a0b0c0d0e0f", "00112233445566778899aabbccddeeff", "69c4e0d86a7b0430d8cdb78070b4c55a"},
    };
    uint8_t M[4][4], Mi[4][4], rk[11][16], s[16], k[16];
    build(&VAR[0], M); invert(M, Mi, 0x11B);
    for (int t = 0; t < 2; t++) {
        char out[33];
        from_hex(fips[t].k, k); from_hex(fips[t].p, s);
        expand_key(k, rk);
        encrypt_rounds(s, rk, M, 0x11B, 10, 1);
        hex(s, out);
        printf("FIPS197 vector %d: %s %s\n", t, out, strcmp(out, fips[t].c) ? "FAIL" : "PASS");
        if (strcmp(out, fips[t].c)) return 1;
        decrypt(s, rk, Mi, 0x11B); hex(s, out);
        if (strcmp(out, fips[t].p)) { puts("FIPS decrypt FAIL"); return 1; }
    }
    printf("{\n");
    for (int v = 0; v < NV; v++) {
        unsigned poly = VAR[v].poly;
        build(&VAR[v], M);
        if (!invert(M, Mi, poly)) { puts("singular"); return 1; }
        int involutory = 1;
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) if (M[i][j] != Mi[i][j]) involutory = 0;
        char out[33];
        from_hex("000102030405060708090a0b0c0d0e0f", k);
        from_hex("00112233445566778899aabbccddeeff", s);
        expand_key(k, rk);
        encrypt_rounds(s, rk, M, poly, 10, 1);
        hex(s, out);
        uint8_t back[16]; memcpy(back, s, 16); decrypt(back, rk, Mi, poly);
        char bk[33]; hex(back, bk);
        int fixed_ok = !strcmp(bk, "00112233445566778899aabbccddeeff");
        int fails = 0;
        for (int n = 0; n < N; n++) {
            uint8_t p[16], q[16];
            for (int i = 0; i < 16; i++) { k[i] = rb(); p[i] = rb(); }
            expand_key(k, rk);
            memcpy(q, p, 16);
            encrypt_rounds(q, rk, M, poly, 10, 1);
            decrypt(q, rk, Mi, poly);
            if (memcmp(p, q, 16)) fails++;
        }
        /* 3-round integral: 100 random keys and constants, active byte 0 */
        int bal3 = 0, bal4 = 0, trials = 100;
        for (int t = 0; t < trials; t++) {
            uint8_t base[16], acc3[16] = {0}, acc4[16] = {0};
            for (int i = 0; i < 16; i++) { k[i] = rb(); base[i] = rb(); }
            expand_key(k, rk);
            for (int x = 0; x < 256; x++) {
                uint8_t a[16], b[16];
                memcpy(a, base, 16); a[0] = (uint8_t)x; memcpy(b, a, 16);
                encrypt_rounds(a, rk, M, poly, 3, 0);
                encrypt_rounds(b, rk, M, poly, 4, 0);
                for (int i = 0; i < 16; i++) { acc3[i] ^= a[i]; acc4[i] ^= b[i]; }
            }
            int z3 = 1, z4 = 1;
            for (int i = 0; i < 16; i++) { if (acc3[i]) z3 = 0; if (acc4[i]) z4 = 0; }
            bal3 += z3; bal4 += z4;
        }
        printf("  \"%s\": {\"polynomial\": \"0x%03X\", \"family\": \"%s\", \"first_row\": \"%02X %02X %02X %02X\", "
               "\"involutory\": %s, \"fixed_vector\": \"%s\", \"fixed_decrypt_ok\": %s, "
               "\"random_roundtrips\": %d, \"roundtrip_failures\": %d, "
               "\"integral3_balanced\": \"%d/%d\", \"integral4_balanced\": \"%d/%d\"}%s\n",
               VAR[v].name, poly, VAR[v].had ? "hadamard" : "circulant",
               VAR[v].row[0], VAR[v].row[1], VAR[v].row[2], VAR[v].row[3],
               involutory ? "true" : "false", out, fixed_ok ? "true" : "false", N, fails,
               bal3, trials, bal4, trials, v + 1 < NV ? "," : "");
    }
    printf("}\n");
    return 0;
}

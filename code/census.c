/*
 * census.c -- independent exhaustive verification for four-word circulant
 * MDS matrices over all polynomial-basis representations of GF(2^8).
 *
 * Written independently of the original notebook/scripts.  Differences in
 * method relative to the original Python code (for cross-validation):
 *   - irreducibility by Rabin's test (x^(2^8) = x mod f, gcd(x^16 - x, f) = 1)
 *     instead of trial division;
 *   - determinants by Gaussian elimination with an inverse table instead of
 *     permutation expansion;
 *   - row canonicalisation by explicit rotation comparison in C.
 *
 * Outputs (to the directory given as argv[1], default "."):
 *   fields.csv         one line per irreducible polynomial
 *   candidates.csv     every rotation-canonical MDS first row with Sigma <= 16
 *   tested_counts.csv  per field: canonical nonzero rows tested, by Sigma
 *   criterion.csv      per field: full-minor test vs. compact criterion
 *   witnesses.csv      every minimum-cost canonical MDS row per field
 *
 * Build: gcc -O2 -std=c11 -o census census.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define BUDGET 16

static int popc(unsigned v) { return __builtin_popcount(v); }

/* ---------- polynomial arithmetic over F2 (bit vectors) ---------------- */
static int pdeg(uint32_t a) { return a ? 31 - __builtin_clz(a) : -1; }

static uint32_t pmod(uint32_t a, uint32_t m) {
    int dm = pdeg(m);
    while (a && pdeg(a) >= dm) a ^= m << (pdeg(a) - dm);
    return a;
}

static uint32_t pmulmod(uint32_t a, uint32_t b, uint32_t m) {
    uint32_t r = 0;
    while (b) {
        if (b & 1) r ^= a;
        b >>= 1;
        a <<= 1;
        a = pmod(a, m);
    }
    return pmod(r, m);
}

static uint32_t pgcd(uint32_t a, uint32_t b) {
    while (b) { uint32_t t = pmod(a, b); a = b; b = t; }
    return a;
}

/* Rabin irreducibility test for degree 8 (only prime divisor of 8 is 2). */
static int irreducible8(uint32_t f) {
    uint32_t x = 2, t = x;
    for (int i = 0; i < 8; i++) t = pmulmod(t, t, f);      /* x^(2^8) */
    if (t != x) return 0;
    t = x;
    for (int i = 0; i < 4; i++) t = pmulmod(t, t, f);      /* x^(2^4) */
    return pgcd(f, t ^ x) == 1;
}

/* ---------- field tables ---------------------------------------------- */
static uint8_t MUL[256][256], INV[256];
static int COST[256];

static void build_field(uint32_t f) {
    for (int a = 0; a < 256; a++)
        for (int b = 0; b < 256; b++)
            MUL[a][b] = (uint8_t)pmulmod((uint32_t)a, (uint32_t)b, f);
    INV[0] = 0;
    for (int a = 1; a < 256; a++)
        for (int b = 1; b < 256; b++)
            if (MUL[a][b] == 1) { INV[a] = (uint8_t)b; break; }
    /* Column j of M_a is the bit vector of a * x^j. */
    COST[0] = 0;
    for (int a = 1; a < 256; a++) {
        int w = 0;
        for (int j = 0; j < 8; j++) w += popc(MUL[a][1u << j]);
        COST[a] = w - 8;
    }
}

/* ---------- determinants and the full minor test ---------------------- */
static uint8_t det_gauss(uint8_t A[4][4], int k) {
    uint8_t M[4][4];
    for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) M[i][j] = A[i][j];
    uint8_t d = 1;
    for (int c = 0; c < k; c++) {
        int p = -1;
        for (int r = c; r < k; r++) if (M[r][c]) { p = r; break; }
        if (p < 0) return 0;
        if (p != c) for (int j = 0; j < k; j++) { uint8_t t = M[p][j]; M[p][j] = M[c][j]; M[c][j] = t; }
        d = MUL[d][M[c][c]];
        uint8_t iv = INV[M[c][c]];
        for (int r = c + 1; r < k; r++) {
            if (!M[r][c]) continue;
            uint8_t fct = MUL[M[r][c]][iv];
            for (int j = c; j < k; j++) M[r][j] ^= MUL[fct][M[c][j]];
        }
    }
    return d;
}

/* Returns the number of vanishing minors among all 69 (0 means MDS). */
static int singular_minors(uint8_t C[4][4]) {
    int bad = 0;
    for (int k = 1; k <= 4; k++) {
        for (unsigned rs = 1; rs < 16; rs++) {
            if (popc(rs) != k) continue;
            for (unsigned cs = 1; cs < 16; cs++) {
                if (popc(cs) != k) continue;
                uint8_t S[4][4];
                int ii = 0;
                for (int i = 0; i < 4; i++) {
                    if (!(rs >> i & 1)) continue;
                    int jj = 0;
                    for (int j = 0; j < 4; j++)
                        if (cs >> j & 1) S[ii][jj++] = C[i][j];
                    ii++;
                }
                if (det_gauss(S, k) == 0) bad++;
            }
        }
    }
    return bad;
}

static void circulant(const uint8_t u[4], uint8_t C[4][4]) {
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) C[i][j] = u[(j - i + 4) % 4];
}

static int is_mds_row(const uint8_t u[4]) {
    uint8_t C[4][4];
    circulant(u, C);
    return singular_minors(C) == 0;
}

/* Compact criterion of the manuscript for circ(1,1,a,b). */
static int criterion(int a, int b) {
    if (a == 0 || a == 1 || b == 0 || b == 1) return 0;
    if (a == b || MUL[a][b] == 1) return 0;
    int a2 = MUL[a][a], b2 = MUL[b][b], a3 = MUL[a2][a], b3 = MUL[b2][b];
    if (a == b2 || b == a2) return 0;
    int q1 = a2 ^ MUL[a][b2] ^ a ^ 1;
    int q2 = a2 ^ b3 ^ b ^ 1;
    int q3 = MUL[a2][b] ^ b2 ^ b ^ 1;
    int q4 = a3 ^ a ^ b2 ^ 1;
    return q1 && q2 && q3 && q4;
}

static int is_canonical(const uint8_t u[4]) {
    for (int s = 1; s < 4; s++) {
        for (int t = 0; t < 4; t++) {
            uint8_t x = u[t], y = u[(t + s) % 4];
            if (y < x) return 0;      /* a rotation is lexicographically smaller */
            if (y > x) break;
        }
    }
    return 1;
}

int main(int argc, char **argv) {
    const char *dir = argc > 1 ? argv[1] : ".";
    char path[512];
    FILE *ff, *fc, *ft, *fk, *fw;
    snprintf(path, sizeof path, "%s/fields.csv", dir);        ff = fopen(path, "w");
    snprintf(path, sizeof path, "%s/candidates.csv", dir);    fc = fopen(path, "w");
    snprintf(path, sizeof path, "%s/tested_counts.csv", dir); ft = fopen(path, "w");
    snprintf(path, sizeof path, "%s/criterion.csv", dir);     fk = fopen(path, "w");
    snprintf(path, sizeof path, "%s/witnesses.csv", dir);     fw = fopen(path, "w");
    if (!ff || !fc || !ft || !fk || !fw) { perror("open"); return 1; }

    fprintf(ff, "polynomial,weight_f,c_star,c_star_elements,inv_x,c_two,c_two_strong,L_f,"
                "sigma_min,gap,min_rows,min_rows_two_ones,min_rows_le_one_one,"
                "sigma_min_11ab,tested_rows,mds_rows\n");
    fprintf(fc, "polynomial,u0,u1,u2,u3,sigma,direct_xor,identity_count\n");
    fprintf(ft, "polynomial,sigma,tested,mds\n");
    fprintf(fk, "polynomial,pairs,mds_pairs,mismatches\n");
    fprintf(fw, "polynomial,u0,u1,u2,u3,sigma\n");

    int nfields = 0, total = 0, tight = 0;
    for (uint32_t f = 0x101; f < 0x200; f += 2) {
        if (!irreducible8(f)) continue;
        nfields++;
        build_field(f);

        /* c*, the elements attaining it, and pair costs. */
        int cstar = 1000;
        for (int a = 2; a < 256; a++) if (COST[a] < cstar) cstar = COST[a];
        char cel[64] = "";
        for (int a = 2; a < 256; a++)
            if (COST[a] == cstar) {
                char t[8]; snprintf(t, sizeof t, "%s%02X", cel[0] ? " " : "", a);
                strcat(cel, t);
            }
        int c2 = 1000, c2s = 1000;
        for (int a = 2; a < 256; a++)
            for (int b = 2; b < 256; b++) {
                if (a == b || MUL[a][b] == 1) continue;
                int s = COST[a] + COST[b];
                if (s < c2) c2 = s;
                if (a != MUL[b][b] && b != MUL[a][a] && s < c2s) c2s = s;
            }
        int L = c2 < 3 * cstar ? c2 : 3 * cstar;

        /* Criterion vs. all 69 minors, every ordered pair (a,b). */
        int mds_pairs = 0, mism = 0, min11 = 1000;
        for (int a = 0; a < 256; a++)
            for (int b = 0; b < 256; b++) {
                uint8_t u[4] = {1, 1, (uint8_t)a, (uint8_t)b};
                int full = is_mds_row(u);
                int crit = criterion(a, b);
                if (full != crit) mism++;
                if (full) {
                    mds_pairs++;
                    if (COST[a] + COST[b] < min11) min11 = COST[a] + COST[b];
                }
            }
        fprintf(fk, "0x%03X,65536,%d,%d\n", f, mds_pairs, mism);

        /* Exhaustive census of canonical rows with nonzero entries, Sigma<=16. */
        int els[256], ne = 0;
        for (int c = 0; c <= BUDGET; c++)          /* sorted by cost: allows break */
            for (int a = 1; a < 256; a++) if (COST[a] == c) els[ne++] = a;
        long tested_by[BUDGET + 1] = {0}, mds_by[BUDGET + 1] = {0};
        long tested = 0, mds = 0;
        int smin = 1000;
        for (int i0 = 0; i0 < ne; i0++) {
            int s0 = COST[els[i0]];
            for (int i1 = 0; i1 < ne; i1++) {
                int s1 = s0 + COST[els[i1]];
                if (s1 > BUDGET) break;
                for (int i2 = 0; i2 < ne; i2++) {
                    int s2 = s1 + COST[els[i2]];
                    if (s2 > BUDGET) break;
                    for (int i3 = 0; i3 < ne; i3++) {
                        int s3 = s2 + COST[els[i3]];
                        if (s3 > BUDGET) break;
                        uint8_t u[4] = {(uint8_t)els[i0], (uint8_t)els[i1],
                                        (uint8_t)els[i2], (uint8_t)els[i3]};
                        if (!is_canonical(u)) continue;
                        tested++; tested_by[s3]++;
                        if (!is_mds_row(u)) continue;
                        mds++; mds_by[s3]++;
                        int ones = (u[0] == 1) + (u[1] == 1) + (u[2] == 1) + (u[3] == 1);
                        fprintf(fc, "0x%03X,%02X,%02X,%02X,%02X,%d,%d,%d\n", f,
                                u[0], u[1], u[2], u[3], s3, 4 * s3 + 96, ones);
                        if (s3 < smin) smin = s3;
                    }
                }
            }
        }
        /* Second pass over the stored census for the minimum witnesses. */
        int nmin = 0, nmin2 = 0, nmin01 = 0;
        for (int i0 = 0; i0 < ne; i0++)
            for (int i1 = 0; i1 < ne; i1++)
                for (int i2 = 0; i2 < ne; i2++)
                    for (int i3 = 0; i3 < ne; i3++) {
                        int s = COST[els[i0]] + COST[els[i1]] + COST[els[i2]] + COST[els[i3]];
                        if (s != smin) continue;
                        uint8_t u[4] = {(uint8_t)els[i0], (uint8_t)els[i1],
                                        (uint8_t)els[i2], (uint8_t)els[i3]};
                        if (!is_canonical(u) || !is_mds_row(u)) continue;
                        int ones = (u[0] == 1) + (u[1] == 1) + (u[2] == 1) + (u[3] == 1);
                        nmin++;
                        if (ones == 2) nmin2++; else nmin01++;
                        fprintf(fw, "0x%03X,%02X,%02X,%02X,%02X,%d\n", f,
                                u[0], u[1], u[2], u[3], s);
                    }
        for (int s = 0; s <= BUDGET; s++)
            if (tested_by[s])
                fprintf(ft, "0x%03X,%d,%ld,%ld\n", f, s, tested_by[s], mds_by[s]);
        fprintf(ff, "0x%03X,%d,%d,%s,%02X,%d,%d,%d,%d,%d,%d,%d,%d,%d,%ld,%ld\n",
                f, popc(f), cstar, cel, INV[2], c2, c2s, L, smin, smin - L,
                nmin, nmin2, nmin01, min11, tested, mds);
        fflush(NULL);
        total += (int)mds;
        tight += (smin == L);
        fprintf(stderr, "0x%03X  c*=%d c2=%d L=%d  min=%d  tested=%ld  mds=%ld  "
                        "crit-mismatch=%d  mdsPairs=%d\n",
                f, cstar, c2, L, smin, tested, mds, mism, mds_pairs);
    }
    fprintf(stderr, "fields=%d total_mds=%d bound_tight=%d\n", nfields, total, tight);
    fclose(ff); fclose(fc); fclose(ft); fclose(fk); fclose(fw);
    return 0;
}

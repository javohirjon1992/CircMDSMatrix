/*
 * degree_survey.c -- exact direct-cost minima of four-word circulant MDS
 * matrices over every polynomial basis of F_{2^n}, for a range of degrees n.
 *
 * For each monic irreducible f of degree n the program computes
 *   - the element costs c_f(u) = wt(M_u) - n,
 *   - c*, E*, c_2, the bounds L and L* (L* only when its hypothesis holds),
 *   - S2: the cheapest pair (a,b) for which circ(1,1,a,b) satisfies the
 *     twelve-condition criterion (re-checked against all 69 minors),
 *   - the exact minimum over ALL four-word circulants, obtained by an
 *     exhaustive search of every row with at most one identity coefficient
 *     and coefficient-cost sum <= S2,
 *   - whether some minimizer has fewer than two identity coefficients.
 *
 * Usage : degree_survey <nmin> <nmax> <per-polynomial.csv> <summary.csv>
 * Build : gcc -O3 -std=c11 -o degree_survey degree_survey.c
 *         (4 <= nmin <= nmax <= 16)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static int n;
static uint32_t F, Q;                       /* modulus, field size */
static int *cost;                           /* cost[u]             */
static uint32_t *srt;                       /* nonidentity elements sorted by cost */

static uint32_t mul(uint32_t a, uint32_t b) {
    uint32_t r = 0;
    while (b) {
        if (b & 1) r ^= a;
        b >>= 1;
        a <<= 1;
        if (a & Q) a ^= F;
    }
    return r;
}

static uint32_t fpow(uint32_t a, uint32_t e) {
    uint32_t r = 1;
    while (e) { if (e & 1) r = mul(r, a); a = mul(a, a); e >>= 1; }
    return r;
}

/* polynomial arithmetic over F_2 for the irreducibility test */
static int deg(uint32_t p) { int d = -1; while (p) { d++; p >>= 1; } return d; }
static uint32_t pmod(uint32_t a, uint32_t b) {
    int db = deg(b);
    for (int d = deg(a); d >= db; d = deg(a)) a ^= b << (d - db);
    return a;
}
static int irreducible(uint32_t f, int nn) {
    if (!(f & 1)) return 0;
    for (uint32_t g = 2; deg(g) <= nn / 2; g++)
        if (pmod(f, g) == 0) return 0;
    return 1;
}

/* determinant of a k x k matrix over the field (Gaussian elimination) */
static uint32_t det(uint32_t m[4][4], int k) {
    uint32_t a[4][4], d = 1;
    memcpy(a, m, sizeof a);
    for (int c = 0; c < k; c++) {
        int p = -1;
        for (int r = c; r < k; r++) if (a[r][c]) { p = r; break; }
        if (p < 0) return 0;
        if (p != c) for (int j = 0; j < k; j++) { uint32_t t = a[p][j]; a[p][j] = a[c][j]; a[c][j] = t; }
        d = mul(d, a[c][c]);
        uint32_t iv = fpow(a[c][c], Q - 2);
        for (int r = c + 1; r < k; r++) if (a[r][c]) {
            uint32_t w = mul(a[r][c], iv);
            for (int j = c; j < k; j++) a[r][j] ^= mul(w, a[c][j]);
        }
    }
    return d;
}

/* all 69 minors of circ(u0,u1,u2,u3) nonzero? */
static int is_mds(const uint32_t u[4]) {
    uint32_t C[4][4], S[4][4];
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) C[i][j] = u[(j - i + 4) & 3];
    for (int rm = 1; rm < 16; rm++) for (int cm = 1; cm < 16; cm++) {
        if (__builtin_popcount(rm) != __builtin_popcount(cm)) continue;
        int k = 0;
        for (int i = 0; i < 4; i++) if (rm >> i & 1) {
            int l = 0;
            for (int j = 0; j < 4; j++) if (cm >> j & 1) S[k][l++] = C[i][j];
            k++;
        }
        if (!det(S, k)) return 0;
    }
    return 1;
}

/* twelve-condition criterion for circ(1,1,a,b) */
static int criterion(uint32_t a, uint32_t b) {
    if (a < 2 || b < 2 || a == b) return 0;
    uint32_t a2 = mul(a, a), b2 = mul(b, b), ab = mul(a, b);
    if (ab == 1 || a == b2 || b == a2) return 0;
    uint32_t q1 = a2 ^ mul(a, b2) ^ a ^ 1;
    uint32_t q2 = a2 ^ mul(b2, b) ^ b ^ 1;
    uint32_t q3 = mul(a2, b) ^ b2 ^ b ^ 1;
    uint32_t q4 = mul(a2, a) ^ a ^ b2 ^ 1;
    return q1 && q2 && q3 && q4;
}

static int cmp_cost(const void *x, const void *y) {
    uint32_t a = *(const uint32_t *)x, b = *(const uint32_t *)y;
    if (cost[a] != cost[b]) return cost[a] - cost[b];
    return a < b ? -1 : a > b;
}

/* search rows with <= 1 identity coefficient and cost sum <= lim;
   returns the least MDS cost found, or -1 */
static int best_few_ones(int lim, int cstar, int m) {
    int best = -1;
    uint32_t u[4];
    /* one identity: (1,u1,u2,u3) */
    for (int i = 0; i < m && cost[srt[i]] + 2 * cstar <= lim; i++)
        for (int j = 0; j < m && cost[srt[i]] + cost[srt[j]] + cstar <= lim; j++)
            for (int k = 0; k < m; k++) {
                int s = cost[srt[i]] + cost[srt[j]] + cost[srt[k]];
                if (s > lim) break;
                if (best >= 0 && s >= best) break;
                u[0] = 1; u[1] = srt[i]; u[2] = srt[j]; u[3] = srt[k];
                if (is_mds(u)) best = s;
            }
    /* no identity */
    for (int i = 0; i < m && cost[srt[i]] + 3 * cstar <= lim; i++)
        for (int j = 0; j < m && cost[srt[i]] + cost[srt[j]] + 2 * cstar <= lim; j++)
            for (int k = 0; k < m && cost[srt[i]] + cost[srt[j]] + cost[srt[k]] + cstar <= lim; k++)
                for (int l = 0; l < m; l++) {
                    int s = cost[srt[i]] + cost[srt[j]] + cost[srt[k]] + cost[srt[l]];
                    if (s > lim) break;
                    if (best >= 0 && s >= best) break;
                    u[0] = srt[i]; u[1] = srt[j]; u[2] = srt[k]; u[3] = srt[l];
                    if (is_mds(u)) best = s;
                }
    return best;
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: %s nmin nmax per_poly.csv summary.csv\n", argv[0]); return 1; }
    int nmin = atoi(argv[1]), nmax = atoi(argv[2]);
    FILE *fp = fopen(argv[3], "w"), *fs = fopen(argv[4], "w");
    if (!fp || !fs || nmin < 4 || nmax > 16 || nmin > nmax) return 1;
    fprintf(fp, "n,polynomial,weight,cstar,size_Estar,hypothesis,c2,L,Lstar,S2,witness_a,witness_b,sigma_min,xd_min,few_ones_best\n");
    fprintf(fs, "n,polynomials,hypothesis_holds,Lstar_tight,min_equals_c2,two_identity_minimum,all_minimizers_two_identity,sigma_min_lo,sigma_min_hi,xd_min_lo,xd_min_hi\n");
    for (n = nmin; n <= nmax; n++) {
        Q = 1u << n;
        cost = malloc(Q * sizeof *cost); srt = malloc(Q * sizeof *srt);
        int npoly = 0, nhyp = 0, ntight = 0, nc2 = 0, ntwo = 0, nall = 0, lo = 1 << 30, hi = 0;
        for (F = Q + 1; F < 2 * Q; F += 2) {
            if (!irreducible(F, n)) continue;
            npoly++;
            for (uint32_t u = 1; u < Q; u++) {
                uint32_t v = u; int w = 0;
                for (int j = 0; j < n; j++) { w += __builtin_popcount(v); v <<= 1; if (v & Q) v ^= F; }
                cost[u] = w - n;
            }
            int m = 0;
            for (uint32_t u = 2; u < Q; u++) srt[m++] = u;
            qsort(srt, m, sizeof *srt, cmp_cost);
            int cstar = cost[srt[0]], ne = 0;
            while (ne < m && cost[srt[ne]] == cstar) ne++;
            int hyp = (ne == 1) || (ne == 2 && mul(srt[0], srt[1]) == 1);
            int c2 = (mul(srt[0], srt[1]) != 1) ? cost[srt[0]] + cost[srt[1]] : cost[srt[0]] + cost[srt[2]];
            int L = c2 < 3 * cstar ? c2 : 3 * cstar;
            int Ls = hyp ? (c2 < 3 * cstar + 1 ? c2 : 3 * cstar + 1) : L;
            /* cheapest two-identity witness */
            int S2 = -1; uint32_t wa = 0, wb = 0;
            int maxc = cost[srt[m - 1]];
            for (int t = c2; t <= 2 * maxc && S2 < 0; t++)
                for (int i = 0; i < m && 2 * cost[srt[i]] <= t && S2 < 0; i++) {
                    int need = t - cost[srt[i]];
                    for (int j = i + 1; j < m && cost[srt[j]] <= need; j++) {
                        if (cost[srt[j]] != need) continue;
                        uint32_t a = srt[i], b = srt[j];
                        if (criterion(a, b)) { S2 = t; wa = a; wb = b; break; }
                        if (criterion(b, a)) { S2 = t; wa = b; wb = a; break; }
                    }
                }
            if (S2 < 0) { fprintf(stderr, "no two-identity MDS circulant for n=%d f=%X\n", n, F); return 2; }
            uint32_t u[4] = {1, 1, wa, wb};
            if (!is_mds(u)) { fprintf(stderr, "criterion/minor mismatch\n"); return 3; }
            int few = best_few_ones(S2, cstar, m);
            int smin = (few >= 0 && few < S2) ? few : S2;
            fprintf(fp, "%d,0x%X,%d,%d,%d,%d,%d,%d,%d,%d,0x%X,0x%X,%d,%d,%d\n", n, F, __builtin_popcount(F),
                    cstar, ne, hyp, c2, L, Ls, S2, wa, wb, smin, 4 * smin + 12 * n, few);
            nhyp += hyp; ntight += (hyp && Ls == smin); nc2 += (smin == c2);
            ntwo += (smin == S2); nall += (few < 0 || few > S2);
            if (smin < lo) lo = smin;
            if (smin > hi) hi = smin;
        }
        fprintf(fs, "%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n", n, npoly, nhyp, ntight, nc2, ntwo, nall, lo, hi,
                4 * lo + 12 * n, 4 * hi + 12 * n);
        fflush(fs); fflush(fp);
        free(cost); free(srt);
    }
    fclose(fp); fclose(fs);
    return 0;
}

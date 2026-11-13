/*
 * slp_tools.c -- reproducible two-input XOR straight-line-program heuristics.
 *
 *   paar   : greedy common-subexpression elimination in the style of Paar
 *            (most frequent pair first); ties broken deterministically
 *            (lexicographically smallest pair) when seed == 0, uniformly at
 *            random otherwise.  Optional depth cap on shared gates.  Residual
 *            output terms are combined by depth-balanced (Huffman-by-depth)
 *            trees.
 *   bp     : the Boyar--Peralta distance heuristic (SEA 2010; the "Improved"
 *            2008 criterion: minimise the sum of target distances, maximise
 *            the Euclidean norm of the distance vector on ties), following
 *            the reference implementation distributed by Kranz et al. (2017).
 *            With seed != 0, remaining ties are broken uniformly at random
 *            (reservoir sampling), i.e. an RNBP-style randomisation.
 *            Optional depth cap on new base elements.
 *
 * Input : BP text format (first line: number of matrices = 1; then "rows cols";
 *         then the 0/1 matrix).  Inputs are x0..x{n-1}.
 * Output: "# xor=<count> depth=<depth>" followed by one instruction per line
 *         "name = a + b"; target outputs are named y<r>.
 *
 * Usage : slp_tools paar|bp <seed> <depthcap|0> < matrix.txt
 * Build : gcc -O3 -std=c11 -o slp_tools slp_tools.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define MAXN 64
#define MAXB 2048

static int NT, NI;                 /* targets, inputs */
static uint64_t TGT[MAXN];

/* ---------------- small RNG (splitmix64) ---------------- */
static uint64_t rs;
static uint64_t rnd(void) {
    uint64_t z = (rs += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}
static int randint(int n) { return (int)(rnd() % (uint64_t)n); }

static void read_matrix(void) {
    int nm;
    if (scanf("%d", &nm) != 1 || scanf("%d %d", &NT, &NI) != 2) { fprintf(stderr, "bad input\n"); exit(1); }
    for (int i = 0; i < NT; i++) {
        TGT[i] = 0;
        for (int j = 0; j < NI; j++) { int b; if (scanf("%d", &b) != 1) exit(1); if (b) TGT[i] |= 1ull << j; }
    }
}

/* ---------------- program bookkeeping ---------------- */
static uint64_t VAL[MAXB];
static int DEP[MAXB], OPA[MAXB], OPB[MAXB], NS;    /* signals */
static int OUTSIG[MAXN];

static int new_gate(int a, int b) {
    VAL[NS] = VAL[a] ^ VAL[b];
    DEP[NS] = 1 + (DEP[a] > DEP[b] ? DEP[a] : DEP[b]);
    OPA[NS] = a; OPB[NS] = b;
    return NS++;
}

static void init_signals(void) {
    NS = 0;
    for (int k = 0; k < NI; k++) { VAL[NS] = 1ull << k; DEP[NS] = 0; OPA[NS] = OPB[NS] = -1; NS++; }
}

static void emit(void) {
    int depth = 0;
    for (int r = 0; r < NT; r++) if (DEP[OUTSIG[r]] > depth) depth = DEP[OUTSIG[r]];
    /* name map: inputs x<k>, outputs y<r>, others t<i> */
    static char name[MAXB][16];
    for (int s = 0; s < NS; s++) {
        if (s < NI) snprintf(name[s], 16, "x%d", s);
        else snprintf(name[s], 16, "t%d", s - NI);
    }
    /* rename the signal that realises each output (first one) */
    for (int r = 0; r < NT; r++) if (OUTSIG[r] >= NI) snprintf(name[OUTSIG[r]], 16, "y%d", r);
    /* sanity: verify values */
    for (int r = 0; r < NT; r++)
        if (VAL[OUTSIG[r]] != TGT[r]) { fprintf(stderr, "internal error: output %d\n", r); exit(2); }
    printf("# xor=%d depth=%d\n", NS - NI, depth);
    for (int s = NI; s < NS; s++) printf("%s = %s + %s\n", name[s], name[OPA[s]], name[OPB[s]]);
    /* outputs equal to inputs or duplicated signals */
    for (int r = 0; r < NT; r++) if (OUTSIG[r] < NI) printf("# y%d = x%d\n", r, OUTSIG[r]);
}

/* ---------------- Paar greedy ---------------- */
static void paar(int seed, int cap) {
    /* each output row is a list (bitset over signals) */
    static uint8_t has[MAXN][MAXB];
    memset(has, 0, sizeof has);
    init_signals();
    for (int r = 0; r < NT; r++) for (int k = 0; k < NI; k++) if (TGT[r] >> k & 1) has[r][k] = 1;
    static int cnt[MAXB][MAXB];
    for (;;) {
        int best = 1, na = 0;
        static int ca[MAXB * 4], cb[MAXB * 4];
        for (int a = 0; a < NS; a++) for (int b = a + 1; b < NS; b++) cnt[a][b] = 0;
        for (int r = 0; r < NT; r++) {
            int idx[MAXB], m = 0;
            for (int s = 0; s < NS; s++) if (has[r][s]) idx[m++] = s;
            for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) cnt[idx[i]][idx[j]]++;
        }
        for (int a = 0; a < NS; a++) for (int b = a + 1; b < NS; b++) {
            int c = cnt[a][b];
            if (c < 2) continue;
            if (cap && 1 + (DEP[a] > DEP[b] ? DEP[a] : DEP[b]) > cap) continue;
            if (c > best) { best = c; na = 0; }
            if (c == best) { if (na < MAXB * 4) { ca[na] = a; cb[na] = b; na++; } }
        }
        if (na == 0) break;
        int pick = seed ? randint(na) : 0;
        int a = ca[pick], b = cb[pick];
        int g = new_gate(a, b);
        for (int r = 0; r < NT; r++) if (has[r][a] && has[r][b]) { has[r][a] = has[r][b] = 0; has[r][g] = 1; }
    }
    /* combine residual terms of each output by depth-balanced trees */
    for (int r = 0; r < NT; r++) {
        int q[MAXB], m = 0;
        for (int s = 0; s < NS; s++) if (has[r][s]) q[m++] = s;
        while (m > 1) {
            /* pop two shallowest (stable: lowest index first) */
            int i1 = 0;
            for (int i = 1; i < m; i++) if (DEP[q[i]] < DEP[q[i1]]) i1 = i;
            int s1 = q[i1]; q[i1] = q[--m];
            int i2 = 0;
            for (int i = 1; i < m; i++) if (DEP[q[i]] < DEP[q[i2]]) i2 = i;
            int s2 = q[i2]; q[i2] = q[--m];
            q[m++] = new_gate(s1, s2);
        }
        OUTSIG[r] = q[0];
    }
}

/* ---------------- Boyar--Peralta ---------------- */
static uint64_t BASE[MAXB];
static int BSIG[MAXB], BS;          /* base element -> signal id */
static int DIST[MAXN], NDIST[MAXN];
static uint64_t NEWB;

static int is_base(uint64_t x) { for (int i = 0; i < BS; i++) if (BASE[i] == x) return 1; return 0; }

static int reachable(uint64_t T, int K, int S) {
    if (BS - S < K) return 0;
    if (K == 0) return 0;
    if (K == 1) { for (int i = S; i < BS; i++) if (BASE[i] == T) return 1; return 0; }
    if (reachable(T ^ BASE[S], K - 1, S + 1)) return 1;
    return reachable(T, K, S + 1);
}

static int new_distance(int u) {
    if (DIST[u] == 0) return 0;
    if (NEWB == TGT[u]) return 0;
    if (reachable(TGT[u] ^ NEWB, DIST[u] - 1, 0)) return DIST[u] - 1;
    return DIST[u];
}

static void bp(int seed, int cap) {
    init_signals();
    BS = 0;
    for (int k = 0; k < NI; k++) { BASE[BS] = 1ull << k; BSIG[BS] = k; BS++; }
    int found = 0;
    for (int u = 0; u < NT; u++) {
        DIST[u] = __builtin_popcountll(TGT[u]) - 1;
        OUTSIG[u] = -1;
        if (DIST[u] == 0) { OUTSIG[u] = __builtin_ctzll(TGT[u]); found++; }
    }
    while (found < NT) {
        int easy = -1;
        for (int u = 0; u < NT; u++) if (DIST[u] == 1) { easy = u; break; }
        int bi = -1, bj = -1;
        if (easy >= 0) {
            /* among pairs realising the target, take the shallowest */
            int bd = 1 << 30;
            for (int i = 0; i < BS; i++) for (int j = i + 1; j < BS; j++)
                if ((BASE[i] ^ BASE[j]) == TGT[easy]) {
                    int d = DEP[BSIG[i]] > DEP[BSIG[j]] ? DEP[BSIG[i]] : DEP[BSIG[j]];
                    if (d < bd) { bd = d; bi = i; bj = j; }
                }
            NEWB = TGT[easy];
            for (int u = 0; u < NT; u++) DIST[u] = new_distance(u);
        } else {
            int mind = 1 << 30, oldnorm = -1, ties = 0;
            static int bestd[MAXN];
            for (int i = 0; i < BS - 1; i++) for (int j = i + 1; j < BS; j++) {
                NEWB = BASE[i] ^ BASE[j];
                if (is_base(NEWB)) continue;
                if (cap) {
                    int d = 1 + (DEP[BSIG[i]] > DEP[BSIG[j]] ? DEP[BSIG[i]] : DEP[BSIG[j]]);
                    if (d > cap) continue;
                }
                int tot = 0;
                for (int u = 0; u < NT; u++) { NDIST[u] = new_distance(u); tot += NDIST[u]; }
                if (tot > mind) continue;
                int norm = 0;
                for (int u = 0; u < NT; u++) norm += NDIST[u] * NDIST[u];
                int better = (tot < mind) || (norm > oldnorm);
                int equal = (tot == mind) && (norm == oldnorm);
                if (better) ties = 1;
                else if (equal && seed) { ties++; if (randint(ties) != 0) continue; }
                if (better || (equal && seed)) {
                    bi = i; bj = j; mind = tot; oldnorm = norm;
                    memcpy(bestd, NDIST, sizeof(int) * NT);
                }
            }
            if (bi < 0) { fprintf(stderr, "depth cap too small\n"); exit(3); }
            memcpy(DIST, bestd, sizeof(int) * NT);
        }
        int g = new_gate(BSIG[bi], BSIG[bj]);
        BASE[BS] = VAL[g]; BSIG[BS] = g; BS++;
        for (int u = 0; u < NT; u++)
            if (OUTSIG[u] < 0 && TGT[u] == VAL[g]) { OUTSIG[u] = g; found++; }
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s paar|bp seed cap < matrix\n", argv[0]); return 1; }
    int seed = atoi(argv[2]), cap = atoi(argv[3]);
    rs = 0x1234567ull + (uint64_t)seed * 0x9E3779B97F4A7C15ull;
    read_matrix();
    if (!strcmp(argv[1], "paar")) paar(seed, cap);
    else if (!strcmp(argv[1], "bp")) bp(seed, cap);
    else return 1;
    emit();
    return 0;
}

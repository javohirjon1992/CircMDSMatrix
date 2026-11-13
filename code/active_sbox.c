/*
 * active_sbox.c -- minimum number of active S-boxes for r-round AES-like
 * truncated (byte-activity) trails with an arbitrary 4x4 MDS layer.
 *
 * Model.  A state activity pattern is a 16-bit mask, bit (row + 4*col).
 * One round maps the activity a_r (S-box inputs of round r) through SubBytes
 * (activity preserved), ShiftRows (bit permutation pi) and the MDS layer,
 * which acts independently on each column: an input column pattern u and an
 * output column pattern v (4-bit masks) are compatible iff u = v = 0 or
 * u, v != 0 and wt(u) + wt(v) >= 5.  For an MDS matrix every such pair is
 * realised by some column difference (the [8,4,5] code {(x, Ax)} has
 * codewords of every support of size >= 5); no pair with wt(u)+wt(v) <= 4 and
 * (u,v) != (0,0) is realisable.  AddRoundKey preserves differences.
 *
 * Recurrence: D_1(a) = wt(a) for a != 0;
 *             D_{r+1}(b) = wt(b) + min { D_r(a) : pi(a) and b column-compatible }.
 * The minimum over b != 0 of D_r(b) is a lower bound on the number of active
 * S-boxes of every r-round differential characteristic (and, with pi replaced
 * by its inverse and the MDS layer by its transpose, of every linear trail).
 *
 * Implementation: brute force over column patterns.  For each target b the
 * minimum factorises over the four columns of pi(a); we compute it by
 * iterating over the 16^4 preimages column by column (a separable min, done
 * explicitly rather than with tensor reductions).
 * Build: gcc -O2 -std=c11 -o active_sbox active_sbox.c
 */
#include <stdio.h>
#include <string.h>
#include <limits.h>

#define INF (INT_MAX / 4)

static int compat(int u, int v) {
    if (u == 0 && v == 0) return 1;
    if (u == 0 || v == 0) return 0;
    return __builtin_popcount(u) + __builtin_popcount(v) >= 5;
}

static int perm[65536];

static void build_perm(int inverse) {
    for (int a = 0; a < 65536; a++) {
        int b = 0;
        for (int r = 0; r < 4; r++)
            for (int c = 0; c < 4; c++) {
                /* ShiftRows: new[r][c] = old[r][(c + r) mod 4]; inverse: old[r][(c - r) mod 4] */
                int src = inverse ? (c - r + 4) % 4 : (c + r) % 4;
                if (a >> (r + 4 * src) & 1) b |= 1 << (r + 4 * c);
            }
        perm[a] = b;
    }
}

static int col(int mask, int c) {        /* 4-bit pattern of column c */
    return (mask >> (4 * c)) & 15;
}

int main(void) {
    static int D[65536], E[65536], P[65536];
    for (int dir = 0; dir < 2; dir++) {
        build_perm(dir);
        for (int a = 0; a < 65536; a++) D[a] = a ? __builtin_popcount(a) : INF;
        printf("%s:", dir ? "linear (inverse ShiftRows)" : "differential (ShiftRows)");
        int best = INF;
        for (int a = 1; a < 65536; a++) if (D[a] < best) best = D[a];
        printf(" %d", best);
        for (int r = 2; r <= 12; r++) {
            /* P[m] = D[a] where m = pi(a): activity seen by the MDS layer */
            for (int a = 0; a < 65536; a++) P[perm[a]] = D[a];
            /* separable minimisation, one column at a time */
            static int T[65536];
            memcpy(T, P, sizeof T);
            for (int c = 0; c < 4; c++) {
                static int U[65536];
                for (int m = 0; m < 65536; m++) {
                    int v = col(m, c), rest = m & ~(15 << (4 * c));
                    int mn = INF;
                    for (int u = 0; u < 16; u++)
                        if (compat(u, v) && T[rest | (u << (4 * c))] < mn) mn = T[rest | (u << (4 * c))];
                    U[m] = mn;
                }
                memcpy(T, U, sizeof T);
            }
            for (int b = 0; b < 65536; b++) E[b] = (b == 0) ? INF : (T[b] >= INF ? INF : T[b] + __builtin_popcount(b));
            memcpy(D, E, sizeof D);
            best = INF;
            for (int b = 1; b < 65536; b++) if (D[b] < best) best = D[b];
            printf(" %d", best);
        }
        printf("\n");
    }
    return 0;
}

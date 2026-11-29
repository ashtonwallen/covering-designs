/* Fast exhaustive checker for (v,k,t) covering designs, for covers too large for
 * check_covering.py. Shares no code with the search programs.
 *
 * Usage: check_covering_fast CERT [v k t]
 * CERT: one block per line, points 1..v; '#' lines are comments; "# covering v k t" sets
 * the parameters. Exit code 0 only on PASS.
 *
 * Method: a bitmap with one bit per t-subset of {0..v-1}, indexed by lexicographic rank
 *   rank(c) = C(v,t) - 1 - sum_i C(v-1-c_i, t-i)
 * (tested against brute-force enumeration at startup). Every t-subset of every block is
 * marked by depth-first enumeration; then every bit must be set.
 */
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned long long u64;
static u64 B[128][16];
static int V, K, T;
static u64 *bits;
static int blk[128];

static void mark(int depth, int start, u64 acc) {
    if (depth == T) {
        u64 r = B[V][T] - 1 - acc;
        bits[r >> 6] |= 1ULL << (r & 63);
        return;
    }
    for (int j = start; j <= K - (T - depth); j++)
        mark(depth + 1, j + 1, acc + B[V - 1 - blk[j]][T - depth]);
}

/* rank test: enumerate all t-subsets of n in lex order, compare with formula */
static int self_test(int n, int t) {
    int c[16];
    for (int i = 0; i < t; i++) c[i] = i;
    u64 idx = 0;
    for (;;) {
        u64 acc = 0;
        for (int i = 0; i < t; i++) acc += B[n - 1 - c[i]][t - i];
        if (B[n][t] - 1 - acc != idx) return 0;
        idx++;
        int i = t - 1;
        while (i >= 0 && c[i] == n - t + i) i--;
        if (i < 0) break;
        c[i]++;
        for (int j = i + 1; j < t; j++) c[j] = c[j - 1] + 1;
    }
    return idx == B[n][t];
}

static int cmp_int(const void *a, const void *b) { return *(const int *)a - *(const int *)b; }

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s CERT [v k t]\n", argv[0]); return 2; }
    for (int n = 0; n < 128; n++)
        for (int r = 0; r < 16; r++)
            B[n][r] = r == 0 ? 1 : n == 0 ? 0 : B[n - 1][r - 1] + B[n - 1][r];
    if (!self_test(12, 5) || !self_test(15, 7) || !self_test(9, 3) || !self_test(20, 2)) {
        printf("FAIL: rank self-test\n");
        return 1;
    }
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror(argv[1]); return 2; }
    if (argc >= 5) { V = atoi(argv[2]); K = atoi(argv[3]); T = atoi(argv[4]); }
    static char line[4096];
    long nblocks = 0, bad = 0;
    int have = argc >= 5;
    while (fgets(line, sizeof line, f)) {
        char *s = line;
        while (*s == ' ' || *s == '\t') s++;
        if (*s == '#') {
            int a, b, c;
            if (!have && sscanf(s + 1, " covering %d %d %d", &a, &b, &c) == 3) { V = a; K = b; T = c; have = 1; }
            continue;
        }
        if (*s == '\n' || *s == '\r' || *s == 0) continue;
        if (!have) { printf("FAIL: parameters missing\n"); return 2; }
        if (!bits) {
            if (V >= 128 || K >= 128 || T >= 16 || T > K || K > V) { printf("FAIL: parameters out of range\n"); return 2; }
            u64 words = B[V][T] / 64 + 1;
            bits = calloc(words, 8);
            if (!bits) { printf("FAIL: out of memory\n"); return 2; }
            printf("parameters v=%d k=%d t=%d, %" PRIu64 " t-subsets\n", V, K, T, (uint64_t)B[V][T]);
        }
        int n = 0;
        char *p = s;
        while (*p) {
            while (*p == ' ' || *p == ',' || *p == '\t' || *p == '\n' || *p == '\r') p++;
            if (!*p) break;
            char *e;
            long x = strtol(p, &e, 10);
            if (e == p) { n = -1; break; }
            if (n < 128) blk[n] = (int)x - 1;
            n++;
            p = e;
        }
        nblocks++;
        int okb = n == K;
        if (okb) {
            qsort(blk, K, sizeof(int), cmp_int);
            for (int i = 0; i < K; i++)
                if (blk[i] < 0 || blk[i] >= V || (i && blk[i] == blk[i - 1])) okb = 0;
        }
        if (!okb) {
            if (bad++ < 5) printf("FAIL: block %ld invalid\n", nblocks);
            continue;
        }
        mark(0, 0, 0);
    }
    fclose(f);
    if (bad) { printf("FAIL: %ld invalid blocks\n", bad); return 1; }
    u64 total = B[V][T], missing = 0, first = 0;
    for (u64 r = 0; r < total; r++) {
        if ((r & 63) == 0 && r + 64 <= total && bits[r >> 6] == ~0ULL) { r += 63; continue; }
        if (!(bits[r >> 6] >> (r & 63) & 1)) { if (!missing) first = r; missing++; }
    }
    printf("%ld blocks listed, %" PRIu64 " t-subsets not covered", nblocks, (uint64_t)missing);
    if (missing) printf(" (first lex rank %" PRIu64 ")", (uint64_t)first);
    printf("\n");
    if (missing) { printf("FAIL\n"); return 1; }
    printf("PASS: every t-subset covered (%ld blocks listed; duplicates not removed)\n", nblocks);
    return 0;
}

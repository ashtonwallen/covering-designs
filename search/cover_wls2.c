// cover_wls2.c: weighted local search for (v,k,t) covering designs, with
// incremental move scores.
//
// Same search as cover_wls (pick an uncovered t-set T, consider every block B
// meeting T in t-1 points and every swap of a point x of B\T for the missing
// point y of T, take the best non-tabu swap by weighted gain, then add 1 to
// the weight of every uncovered t-set). What changes is the bookkeeping:
//   brk[b][p]  total weight of t-sets that block b covers alone and that
//              contain point p (the weight lost if p leaves b);
//   own[S]     sum of the ids of the blocks covering t-set S, which names the
//              owner when S is covered once.
// With these, all k-t+1 swaps for one (B, y) are scored in a single pass over
// the (t-1)-subsets of B instead of one pass per swap. Build with -DCHECK to
// recompute brk by brute force every few thousand steps.
//
// Usage: cover_wls2 v k t infile outprefix seconds seed [tenure walk unused drop]
// Output: <outprefix>_<size>.txt for each size reached.

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXV 128
#define MAXK 32
#define MAXT 9
#define FLAG 0x8000u
#define CNT 0x7FFFu
#define WMAX 60000

typedef struct { uint64_t lo, hi; } mask_t;

static int V, K, T;
static uint64_t binom[MAXV + 1][MAXT + 2];
static uint64_t ntsets;
static uint16_t *cov, *w;
static uint32_t *own;
static uint32_t *ulist;
static uint64_t ulen, ucap;
static int64_t unc;

static int nb, cap_b;
static uint8_t (*blk)[MAXK];
static mask_t *bmask;
static int64_t (*brk)[MAXV];
static int32_t (*brkc)[MAXV];
static uint32_t (*added)[MAXV];

static uint8_t *comb_k, *comb_km1, *comb_ktm1;  // t-of-k, (t-1)-of-(k-1), (t-1)-of-k
static int ncomb_k, ncomb_km1, ncomb_ktm1;

static uint64_t rs[2];
static inline uint64_t rnd(void) {
  uint64_t s1 = rs[0], s0 = rs[1];
  rs[0] = s0;
  s1 ^= s1 << 23;
  rs[1] = s1 ^ s0 ^ (s1 >> 17) ^ (s0 >> 26);
  return rs[1] + s0;
}
static inline uint64_t rndn(uint64_t n) { return rnd() % n; }
static inline double rndu(void) { return (rnd() >> 11) * (1.0 / 9007199254740992.0); }
static double now(void) { return (double)clock() / CLOCKS_PER_SEC; }

static inline int mpop(mask_t a) { return __builtin_popcountll(a.lo) + __builtin_popcountll(a.hi); }
static inline mask_t mand(mask_t a, mask_t b) { return (mask_t){a.lo & b.lo, a.hi & b.hi}; }
static inline void mset(mask_t *m, int p) {
  if (p < 64) m->lo |= 1ULL << p; else m->hi |= 1ULL << (p - 64);
}
static inline void mclr(mask_t *m, int p) {
  if (p < 64) m->lo &= ~(1ULL << p); else m->hi &= ~(1ULL << (p - 64));
}
static inline int mhas(mask_t m, int p) { return p < 64 ? (m.lo >> p) & 1 : (m.hi >> (p - 64)) & 1; }

static void make_combs(int n, int r, uint8_t **out, int *cnt) {
  int c = (int)binom[n][r];
  *out = malloc((size_t)c * (r ? r : 1));
  *cnt = c;
  int idx[MAXT + 1], i, j = 0;
  for (i = 0; i < r; i++) idx[i] = i;
  while (1) {
    for (i = 0; i < r; i++) (*out)[j * r + i] = (uint8_t)idx[i];
    j++;
    if (r == 0) break;
    i = r - 1;
    while (i >= 0 && idx[i] == n - r + i) i--;
    if (i < 0) break;
    idx[i]++;
    for (int q = i + 1; q < r; q++) idx[q] = idx[q - 1] + 1;
  }
}

static inline uint64_t rank_sorted(const uint8_t *a, int n) {
  uint64_t r = 0;
  for (int i = 0; i < n; i++) r += binom[a[i]][i + 1];
  return r;
}

// sorted (t-1)-set R plus point z -> sorted t-set S, returns its rank
static inline uint64_t with_point(const uint8_t *R, int z, uint8_t *S) {
  int i = 0, j = 0;
  while (i < T - 1 && R[i] < z) S[j++] = R[i++];
  S[j++] = (uint8_t)z;
  while (i < T - 1) S[j++] = R[i++];
  return rank_sorted(S, T);
}

static void unrank(uint64_t r, uint8_t *a) {
  int x = V - 1;
  for (int i = T; i >= 1; i--) {
    while (binom[x][i] > r) x--;
    a[i - 1] = (uint8_t)x;
    r -= binom[x][i];
    x--;
  }
}

static inline void push_unc(uint64_t idx) {
  if (cov[idx] & FLAG) return;
  cov[idx] |= FLAG;
  if (ulen == ucap) {
    ucap = ucap ? ucap * 2 : 1024;
    ulist = realloc(ulist, ucap * sizeof *ulist);
  }
  ulist[ulen++] = (uint32_t)idx;
}

static inline void brk_add(int b, const uint8_t *S, int64_t wt, int c) {
  for (int i = 0; i < T; i++) { brk[b][S[i]] += wt; brkc[b][S[i]] += c; }
}

// block b starts covering t-set S
static inline void cov_inc(uint64_t idx, const uint8_t *S, int b) {
  uint16_t v = cov[idx];
  int c = v & CNT;
  if (c == 0) { unc--; own[idx] = (uint32_t)b; brk_add(b, S, w[idx], 1); }
  else {
    if (c == 1) brk_add((int)own[idx], S, -(int64_t)w[idx], -1);
    own[idx] += (uint32_t)b;
  }
  cov[idx] = v + 1;
}

// block b stops covering t-set S
static inline void cov_dec(uint64_t idx, const uint8_t *S, int b) {
  uint16_t v = cov[idx];
  int c = v & CNT;
  own[idx] -= (uint32_t)b;
  cov[idx] = v - 1;
  if (c == 1) { brk_add(b, S, -(int64_t)w[idx], -1); unc++; push_unc(idx); }
  else if (c == 2) brk_add((int)own[idx], S, w[idx], 1);
}

static void block_tsets(int b, int sign) {
  uint8_t S[MAXT];
  for (int c = 0; c < ncomb_k; c++) {
    const uint8_t *cc = comb_k + c * T;
    for (int i = 0; i < T; i++) S[i] = blk[b][cc[i]];
    uint64_t idx = rank_sorted(S, T);
    if (sign > 0) cov_inc(idx, S, b); else cov_dec(idx, S, b);
  }
}

static void rebuild(void) {
  memset(cov, 0, ntsets * sizeof *cov);
  memset(own, 0, ntsets * sizeof *own);
  memset(brk, 0, (size_t)cap_b * sizeof *brk);
  memset(brkc, 0, (size_t)cap_b * sizeof *brkc);
  unc = (int64_t)ntsets;
  ulen = 0;
  for (int b = 0; b < nb; b++) block_tsets(b, +1);
  for (uint64_t i = 0; i < ntsets; i++)
    if (cov[i] == 0) push_unc(i);
}

#ifdef CHECK
static void check_brk(void) {
  static int64_t (*tb)[MAXV];
  if (!tb) tb = malloc((size_t)cap_b * sizeof *tb);
  memset(tb, 0, (size_t)nb * sizeof *tb);
  uint8_t S[MAXT];
  int64_t u = 0;
  for (uint64_t i = 0; i < ntsets; i++) u += (cov[i] & CNT) == 0;
  if (u != unc) { fprintf(stderr, "CHECK: unc %lld vs %lld\n", (long long)unc, (long long)u); exit(3); }
  for (int b = 0; b < nb; b++)
    for (int c = 0; c < ncomb_k; c++) {
      const uint8_t *cc = comb_k + c * T;
      for (int i = 0; i < T; i++) S[i] = blk[b][cc[i]];
      uint64_t idx = rank_sorted(S, T);
      if ((cov[idx] & CNT) == 1) {
        if (own[idx] != (uint32_t)b) { fprintf(stderr, "CHECK: owner\n"); exit(3); }
        for (int i = 0; i < T; i++) tb[b][S[i]] += w[idx];
      }
    }
  for (int b = 0; b < nb; b++)
    for (int i = 0; i < K; i++)
      if (tb[b][blk[b][i]] != brk[b][blk[b][i]]) {
        fprintf(stderr, "CHECK: brk[%d][%d] %lld vs %lld\n", b, blk[b][i], (long long)brk[b][blk[b][i]],
                (long long)tb[b][blk[b][i]]);
        exit(3);
      }
}
#endif

static void drop_best_block(void) {
  int best = 0;
  int64_t bu = INT64_MAX;
  for (int b = 0; b < nb; b++) {
    int64_t u = 0;
    for (int i = 0; i < K; i++) u += brkc[b][blk[b][i]];
    if (u < bu || (u == bu && (rnd() & 1))) { bu = u; best = b; }
  }
  block_tsets(best, -1);
  nb--;
  if (best != nb) {
    // move block nb into slot best: fix the id sums of the t-sets it covers
    uint8_t S[MAXT];
    for (int c = 0; c < ncomb_k; c++) {
      const uint8_t *cc = comb_k + c * T;
      for (int i = 0; i < T; i++) S[i] = blk[nb][cc[i]];
      own[rank_sorted(S, T)] += (uint32_t)best - (uint32_t)nb;
    }
    memcpy(blk[best], blk[nb], MAXK);
    bmask[best] = bmask[nb];
    memcpy(brk[best], brk[nb], sizeof brk[0]);
    memcpy(brkc[best], brkc[nb], sizeof brkc[0]);
    memcpy(added[best], added[nb], sizeof added[0]);
  }
  memset(brk[nb], 0, sizeof brk[0]);
  memset(brkc[nb], 0, sizeof brkc[0]);
}

static void write_cover(const char *prefix) {
  char path[1024], tmp[1100];
  snprintf(path, sizeof path, "%s_%d.txt", prefix, nb);
  snprintf(tmp, sizeof tmp, "%s.tmp", path);
  FILE *f = fopen(tmp, "w");
  if (!f) { perror(tmp); return; }
  for (int b = 0; b < nb; b++) {
    for (int i = 0; i < K; i++) fprintf(f, i ? " %d" : "%d", blk[b][i] + 1);
    fputc('\n', f);
  }
  fclose(f);
  remove(path);
  rename(tmp, path);
}

static int cmp_u8(const void *a, const void *b) { return *(const uint8_t *)a - *(const uint8_t *)b; }

int main(int argc, char **argv) {
  if (argc < 8) {
    fprintf(stderr, "usage: %s v k t infile outprefix seconds seed [tenure walk unused drop]\n", argv[0]);
    return 1;
  }
  V = atoi(argv[1]); K = atoi(argv[2]); T = atoi(argv[3]);
  const char *inf = argv[4], *outp = argv[5];
  double secs = atof(argv[6]);
  uint64_t seed = strtoull(argv[7], 0, 10);
  int tenure = argc > 8 ? (int)atof(argv[8]) : 10;
  double walk = argc > 9 ? atof(argv[9]) : 0.0;
  int drop = argc > 11 ? atoi(argv[11]) : 1;
  if (V > MAXV || K > MAXK || T > MAXT || T < 2 || K <= T) { fprintf(stderr, "bad params\n"); return 1; }

  for (int n = 0; n <= MAXV; n++) {
    binom[n][0] = 1;
    for (int r = 1; r <= MAXT + 1; r++) binom[n][r] = n ? binom[n - 1][r - 1] + binom[n - 1][r] : 0;
  }
  ntsets = binom[V][T];
  if (ntsets > 0xFFFFFFF0ULL) { fprintf(stderr, "too many t-sets\n"); return 1; }
  cov = calloc(ntsets, sizeof *cov);
  w = malloc(ntsets * sizeof *w);
  own = calloc(ntsets, sizeof *own);
  if (!cov || !w || !own) { fprintf(stderr, "oom\n"); return 1; }
  for (uint64_t i = 0; i < ntsets; i++) w[i] = 1;
  make_combs(K, T, &comb_k, &ncomb_k);
  make_combs(K - 1, T - 1, &comb_km1, &ncomb_km1);
  make_combs(K, T - 1, &comb_ktm1, &ncomb_ktm1);
  rs[0] = seed * 0x9E3779B97F4A7C15ULL + 1;
  rs[1] = (seed + 7) * 0xBF58476D1CE4E5B9ULL + 3;
  for (int i = 0; i < 20; i++) rnd();

  FILE *f = fopen(inf, "r");
  if (!f) { perror(inf); return 1; }
  int n_in = 0, cap_in = 1024;
  uint8_t (*in)[MAXK] = malloc((size_t)cap_in * MAXK);
  char line[4096];
  while (fgets(line, sizeof line, f)) {
    int pts[MAXK], n = 0;
    char *p = line;
    while (*p == ' ' || *p == '\t') p++;
    if (*p == '#') continue;
    while (*p && n < MAXK) {
      while (*p && (*p < '0' || *p > '9')) p++;
      if (!*p) break;
      pts[n++] = (int)strtol(p, &p, 10);
    }
    if (n == 0) continue;
    if (n != K) { fprintf(stderr, "block with %d points\n", n); return 1; }
    if (n_in == cap_in) { cap_in *= 2; in = realloc(in, (size_t)cap_in * MAXK); }
    memset(in[n_in], 0, MAXK);
    for (int i = 0; i < K; i++) {
      if (pts[i] < 1 || pts[i] > V) { fprintf(stderr, "point out of range\n"); return 1; }
      in[n_in][i] = (uint8_t)(pts[i] - 1);
    }
    qsort(in[n_in], K, 1, cmp_u8);
    n_in++;
  }
  fclose(f);
  cap_b = n_in + 1;
  blk = malloc((size_t)cap_b * MAXK);
  bmask = calloc(cap_b, sizeof *bmask);
  brk = malloc((size_t)cap_b * sizeof *brk);
  brkc = malloc((size_t)cap_b * sizeof *brkc);
  added = calloc(cap_b, sizeof *added);
  int *cand = malloc((size_t)cap_b * sizeof *cand);
  if (!blk || !brk || !brkc || !added) { fprintf(stderr, "oom\n"); return 1; }
  nb = n_in;
  for (int b = 0; b < nb; b++) {
    memcpy(blk[b], in[b], MAXK);
    for (int i = 0; i < K; i++) mset(&bmask[b], blk[b][i]);
  }
  free(in);

  rebuild();
  fprintf(stderr, "loaded %d blocks, uncovered %lld of %llu\n", nb, (long long)unc, (unsigned long long)ntsets);
  int start_nb = nb;
  for (int d = 0; d < drop; d++) drop_best_block();
  fprintf(stderr, "dropped to %d blocks, uncovered %lld\n", nb, (long long)unc);

  double t_start = now(), last_report = t_start;
  uint64_t it = 0;
  int64_t best_unc = unc;
  uint8_t tset[MAXT], rest[MAXK], R[MAXT], S[MAXT];
  int64_t sub[MAXV];
  int32_t subc[MAXV];

  while (1) {
    if (unc == 0) {
      // independent recount before saving
      uint16_t *c2 = calloc(ntsets, sizeof *c2);
      int64_t u2 = 0;
      for (int b = 0; b < nb; b++)
        for (int c = 0; c < ncomb_k; c++) {
          const uint8_t *cc = comb_k + c * T;
          for (int i = 0; i < T; i++) S[i] = blk[b][cc[i]];
          c2[rank_sorted(S, T)] = 1;
        }
      for (uint64_t i = 0; i < ntsets; i++) u2 += c2[i] == 0;
      free(c2);
      if (u2 != 0) { fprintf(stderr, "BUG: recount says %lld uncovered\n", (long long)u2); return 2; }
      write_cover(outp);
      printf("FOUND %d %d %d size %d (start %d) at %.1fs it %llu\n", V, K, T, nb, start_nb,
             now() - t_start, (unsigned long long)it);
      fflush(stdout);
      drop_best_block();
      best_unc = unc;
      continue;  // the dropped block may have been redundant (unc still 0)
    }
    if ((it & 255) == 0) {
      double tn = now();
      if (tn - t_start > secs) break;
      if (tn - last_report > 30) {
        last_report = tn;
        fprintf(stderr, "[%.0fs] size %d unc %lld best %lld it %llu\n", tn - t_start, nb,
                (long long)unc, (long long)best_unc, (unsigned long long)it);
      }
    }
#ifdef CHECK
    if (it % 2000 == 0) check_brk();
#endif
    it++;

    // heaviest of three random uncovered t-sets
    uint64_t tidx = 0;
    int got = 0;
    for (int tries = 0; got < 3 && tries < 12 && ulen; tries++) {
      uint64_t i = rndn(ulen);
      uint64_t idx = ulist[i];
      if (cov[idx] & CNT) { cov[idx] &= ~FLAG; ulist[i] = ulist[--ulen]; continue; }
      if (!got || w[idx] > w[tidx]) tidx = idx;
      got++;
    }
    if (!got) continue;
    unrank(tidx, tset);
    mask_t tm = {0, 0};
    for (int i = 0; i < T; i++) mset(&tm, tset[i]);

    int nc = 0;
    for (int b = 0; b < nb; b++)
      if (mpop(mand(bmask[b], tm)) == T - 1) cand[nc++] = b;

    int bb = -1, bx = -1, by = -1, nties = 0;
    int64_t bscore = INT64_MIN;
    if (nc && rndu() >= walk) {
      for (int ci = 0; ci < nc; ci++) {
        int b = cand[ci], y = -1;
        for (int i = 0; i < T; i++)
          if (!mhas(bmask[b], tset[i])) { y = tset[i]; break; }
        int64_t tot = 0;
        int32_t totc = 0;
        for (int i = 0; i < K; i++) { sub[blk[b][i]] = 0; subc[blk[b][i]] = 0; }
        for (int c = 0; c < ncomb_ktm1; c++) {
          const uint8_t *cc = comb_ktm1 + c * (T - 1);
          for (int i = 0; i < T - 1; i++) R[i] = blk[b][cc[i]];
          uint64_t idx = with_point(R, y, S);
          if ((cov[idx] & CNT) == 0) {
            int64_t u = w[idx];
            tot += u; totc++;
            for (int i = 0; i < T - 1; i++) { sub[R[i]] += u; subc[R[i]]++; }
          }
        }
        for (int xi = 0; xi < K; xi++) {
          int x = blk[b][xi];
          if (mhas(tm, x)) continue;
          int64_t score = (tot - sub[x]) - brk[b][x];
          int64_t dunc = brkc[b][x] - (totc - subc[x]);
          int tabu = added[b][x] && it - added[b][x] < (uint64_t)tenure;
          if (tabu && unc + dunc >= best_unc) continue;
          if (score > bscore) { bscore = score; bb = b; bx = x; by = y; nties = 1; }
          else if (score == bscore && rndn(++nties) == 0) { bb = b; bx = x; by = y; }
        }
      }
    }
    if (bb < 0) {  // random walk: move one block toward T
      bb = (int)rndn(nb);
      int m = 0, opts[MAXK];
      for (int i = 0; i < T; i++)
        if (!mhas(bmask[bb], tset[i])) opts[m++] = tset[i];
      by = opts[rndn(m)];
      m = 0;
      for (int i = 0; i < K; i++)
        if (!mhas(tm, blk[bb][i])) opts[m++] = blk[bb][i];
      bx = opts[rndn(m)];
    }

    // apply bx -> by in block bb
    int nr = 0;
    for (int i = 0; i < K; i++)
      if (blk[bb][i] != bx) rest[nr++] = blk[bb][i];
    for (int c = 0; c < ncomb_km1; c++) {
      const uint8_t *cc = comb_km1 + c * (T - 1);
      for (int i = 0; i < T - 1; i++) R[i] = rest[cc[i]];
      uint64_t idx = with_point(R, bx, S);
      cov_dec(idx, S, bb);
    }
    for (int c = 0; c < ncomb_km1; c++) {
      const uint8_t *cc = comb_km1 + c * (T - 1);
      for (int i = 0; i < T - 1; i++) R[i] = rest[cc[i]];
      uint64_t idx = with_point(R, by, S);
      cov_inc(idx, S, bb);
    }
    mclr(&bmask[bb], bx);
    mset(&bmask[bb], by);
    memcpy(blk[bb], rest, nr);
    blk[bb][nr] = (uint8_t)by;
    qsort(blk[bb], K, 1, cmp_u8);
    added[bb][by] = (uint32_t)it;
    if (unc < best_unc) best_unc = unc;

    // raise the weight of every uncovered t-set (uncovered sets carry no brk)
    int sat = 0;
    for (uint64_t i = 0; i < ulen;) {
      uint64_t idx = ulist[i];
      if (cov[idx] & CNT) { cov[idx] &= ~FLAG; ulist[i] = ulist[--ulen]; continue; }
      if (++w[idx] >= WMAX) sat = 1;
      i++;
    }
    if (sat) {
      for (uint64_t i = 0; i < ntsets; i++) w[i] = (uint16_t)((w[i] + 1) / 2);
      rebuild();
    }
  }
  printf("END %d %d %d size %d best_unc %lld it %llu\n", V, K, T, nb, (long long)best_unc,
         (unsigned long long)it);
  return 0;
}

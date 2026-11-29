// cover_wls.c: weighted local search with tabu for (v,k,t) covering designs.
//
// Starts from a covering (one block per line, 1-based points), drops blocks
// to reach a smaller target size, then anneals on the number of uncovered
// t-sets. Same moves as cover_sa (pick an uncovered t-set T, pick a block
// B meeting T in t-1 points, swap one point of B\T for the missing point of T.
// Every time the cost hits zero the covering is written out and another block
// is dropped.
//
// Usage: cover_wls v k t infile outprefix seconds seed [tenure walk_prob unused drop]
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

typedef struct { uint64_t lo, hi; } mask_t;

static int V, K, T;
static uint64_t binom[MAXV + 1][MAXT + 2];
static uint64_t ntsets;
static uint16_t *cov;
static uint32_t *ulist;
static uint64_t ulen, ucap;
static int64_t unc;

static int nb, cap_b;
static uint8_t (*blk)[MAXK];  // sorted points, 0-based
static mask_t *bmask;

static uint8_t *comb_km1;  // (t-1)-subsets of k-1 positions
static int ncomb_km1;
static uint8_t *comb_k;  // t-subsets of k positions
static int ncomb_k;

static uint64_t *ix_buf, *iy_buf;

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

static void block_apply(int b, int sign) {
  uint8_t s[MAXT];
  for (int c = 0; c < ncomb_k; c++) {
    const uint8_t *cc = comb_k + c * T;
    for (int i = 0; i < T; i++) s[i] = blk[b][cc[i]];
    uint64_t idx = rank_sorted(s, T);
    uint16_t v = cov[idx];
    if (sign > 0) {
      if ((v & CNT) == 0) unc--;
      cov[idx] = v + 1;
    } else {
      cov[idx] = v - 1;
      if ((v & CNT) == 1) { unc++; push_unc(idx); }
    }
  }
}

static int unique_count(int b) {
  uint8_t s[MAXT];
  int u = 0;
  for (int c = 0; c < ncomb_k; c++) {
    const uint8_t *cc = comb_k + c * T;
    for (int i = 0; i < T; i++) s[i] = blk[b][cc[i]];
    if ((cov[rank_sorted(s, T)] & CNT) == 1) u++;
  }
  return u;
}

static void drop_best_block(void) {
  int best = 0, bu = 1 << 30;
  for (int b = 0; b < nb; b++) {
    int u = unique_count(b);
    if (u < bu || (u == bu && (rnd() & 1))) { bu = u; best = b; }
  }
  block_apply(best, -1);
  nb--;
  memcpy(blk[best], blk[nb], MAXK);
  bmask[best] = bmask[nb];
}

static uint64_t full_recount(void) {
  // Independent recount of uncovered t-sets from the block list.
  memset(cov, 0, ntsets * sizeof *cov);
  uint8_t s[MAXT];
  for (int b = 0; b < nb; b++)
    for (int c = 0; c < ncomb_k; c++) {
      const uint8_t *cc = comb_k + c * T;
      for (int i = 0; i < T; i++) s[i] = blk[b][cc[i]];
      uint64_t idx = rank_sorted(s, T);
      if (cov[idx] < CNT) cov[idx]++;
    }
  uint64_t u = 0;
  ulen = 0;
  for (uint64_t i = 0; i < ntsets; i++)
    if (cov[i] == 0) { u++; push_unc(i); }
  unc = (int64_t)u;
  return u;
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
  double T0 = argc > 8 ? atof(argv[8]) : 1.0;
  double T1 = argc > 9 ? atof(argv[9]) : 0.1;
  double cycle = argc > 10 ? atof(argv[10]) : 10.0;  // seconds per cooling cycle
  int drop = argc > 11 ? atoi(argv[11]) : 1;
  if (V > MAXV || K > MAXK || T > MAXT || T < 2 || K <= T) { fprintf(stderr, "bad params\n"); return 1; }

  for (int n = 0; n <= MAXV; n++) {
    binom[n][0] = 1;
    for (int r = 1; r <= MAXT + 1; r++) binom[n][r] = n ? binom[n - 1][r - 1] + binom[n - 1][r] : 0;
  }
  ntsets = binom[V][T];
  if (ntsets > 0xFFFFFFF0ULL) { fprintf(stderr, "too many t-sets\n"); return 1; }
  cov = calloc(ntsets, sizeof *cov);
  if (!cov) { fprintf(stderr, "oom\n"); return 1; }
  make_combs(K - 1, T - 1, &comb_km1, &ncomb_km1);
  make_combs(K, T, &comb_k, &ncomb_k);
  ix_buf = malloc((size_t)ncomb_km1 * sizeof *ix_buf);
  iy_buf = malloc((size_t)ncomb_km1 * sizeof *iy_buf);
  rs[0] = seed * 0x9E3779B97F4A7C15ULL + 1;
  rs[1] = (seed + 7) * 0xBF58476D1CE4E5B9ULL + 3;
  for (int i = 0; i < 20; i++) rnd();

  FILE *f = fopen(inf, "r");
  if (!f) { perror(inf); return 1; }
  cap_b = 1024;
  blk = malloc((size_t)cap_b * MAXK);
  bmask = malloc((size_t)cap_b * sizeof *bmask);
  nb = 0;
  char line[4096];
  while (fgets(line, sizeof line, f)) {
    int pts[MAXK], n = 0;
    char *p = line;
    while (*p == ' ' || *p == '	') p++;
    if (*p == '#') continue;
    while (*p && n < MAXK) {
      while (*p && (*p < '0' || *p > '9')) p++;
      if (!*p) break;
      pts[n++] = (int)strtol(p, &p, 10);
    }
    if (n == 0) continue;
    if (n != K) { fprintf(stderr, "block with %d points\n", n); return 1; }
    if (nb == cap_b) {
      cap_b *= 2;
      blk = realloc(blk, (size_t)cap_b * MAXK);
      bmask = realloc(bmask, (size_t)cap_b * sizeof *bmask);
    }
    memset(blk[nb], 0, MAXK);
    bmask[nb] = (mask_t){0, 0};
    for (int i = 0; i < K; i++) {
      if (pts[i] < 1 || pts[i] > V) { fprintf(stderr, "point out of range\n"); return 1; }
      blk[nb][i] = (uint8_t)(pts[i] - 1);
      mset(&bmask[nb], pts[i] - 1);
    }
    qsort(blk[nb], K, 1, cmp_u8);
    nb++;
  }
  fclose(f);

  uint64_t u0 = full_recount();
  fprintf(stderr, "loaded %d blocks, uncovered %llu of %llu\n", nb, (unsigned long long)u0,
          (unsigned long long)ntsets);
  int start_nb = nb;
  for (int d = 0; d < drop; d++) drop_best_block();
  fprintf(stderr, "dropped to %d blocks, uncovered %lld\n", nb, (long long)unc);

  int tenure = (int)T0;
  double walk = T1;
  (void)cycle;
  uint16_t *w = malloc(ntsets * sizeof *w);
  uint32_t *added = calloc((size_t)cap_b * MAXV, sizeof *added);  // iteration a point entered a block
  if (!w || !added) { fprintf(stderr, "oom\n"); return 1; }
  for (uint64_t i = 0; i < ntsets; i++) w[i] = 1;

  int *cand = malloc((size_t)cap_b * sizeof *cand);
  double t_start = now(), last_report = t_start;
  uint64_t it = 0;
  int64_t best_unc = unc;
  uint8_t tset[MAXT], rest[MAXK], R[MAXT];

  while (1) {
    if (unc == 0) {
      uint64_t chk = full_recount();
      if (chk != 0) { fprintf(stderr, "BUG: recount says %llu uncovered\n", (unsigned long long)chk); return 2; }
      write_cover(outp);
      printf("FOUND %d %d %d size %d (start %d) at %.1fs it %llu\n", V, K, T, nb, start_nb,
             now() - t_start, (unsigned long long)it);
      fflush(stdout);
      drop_best_block();
      best_unc = unc;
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
    it++;

    uint64_t tidx;
    while (1) {
      uint64_t i = rndn(ulen);
      tidx = ulist[i];
      if ((cov[tidx] & CNT) == 0) break;
      cov[tidx] &= ~FLAG;
      ulist[i] = ulist[--ulen];
    }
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
        for (int xi = 0; xi < K; xi++) {
          int x = blk[b][xi];
          if (mhas(tm, x)) continue;
          int nr = 0;
          for (int i = 0; i < K; i++)
            if (i != xi) rest[nr++] = blk[b][i];
          int64_t score = 0, dunc = 0;
          for (int c = 0; c < ncomb_km1; c++) {
            const uint8_t *cc = comb_km1 + c * (T - 1);
            for (int i = 0; i < T - 1; i++) R[i] = rest[cc[i]];
            int px = 0, py = 0;
            for (int i = 0; i < T - 1; i++) { px += R[i] < x; py += R[i] < y; }
            uint64_t ix = binom[x][px + 1], iy = binom[y][py + 1];
            for (int i = 0; i < T - 1; i++) {
              uint64_t pre = binom[R[i]][i + 1], suf = binom[R[i]][i + 2];
              ix += i < px ? pre : suf;
              iy += i < py ? pre : suf;
            }
            if ((cov[ix] & CNT) == 1) { score -= w[ix]; dunc++; }
            if ((cov[iy] & CNT) == 0) { score += w[iy]; dunc--; }
          }
          int tabu = it - added[(size_t)b * MAXV + x] < (uint64_t)tenure && added[(size_t)b * MAXV + x];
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
      int px = 0, py = 0;
      for (int i = 0; i < T - 1; i++) { px += R[i] < bx; py += R[i] < by; }
      uint64_t ix = binom[bx][px + 1], iy = binom[by][py + 1];
      for (int i = 0; i < T - 1; i++) {
        uint64_t pre = binom[R[i]][i + 1], suf = binom[R[i]][i + 2];
        ix += i < px ? pre : suf;
        iy += i < py ? pre : suf;
      }
      uint16_t vx = cov[ix];
      cov[ix] = vx - 1;
      if ((vx & CNT) == 1) { unc++; push_unc(ix); }
      uint16_t vy = cov[iy];
      if ((vy & CNT) == 0) unc--;
      cov[iy] = vy + 1;
    }
    mclr(&bmask[bb], bx);
    mset(&bmask[bb], by);
    memcpy(blk[bb], rest, nr);
    blk[bb][nr] = (uint8_t)by;
    qsort(blk[bb], K, 1, cmp_u8);
    added[(size_t)bb * MAXV + by] = (uint32_t)it;
    if (unc < best_unc) best_unc = unc;

    // raise the weight of every uncovered t-set
    int sat = 0;
    for (uint64_t i = 0; i < ulen;) {
      uint64_t idx = ulist[i];
      if (cov[idx] & CNT) { cov[idx] &= ~FLAG; ulist[i] = ulist[--ulen]; continue; }
      if (++w[idx] >= 60000) sat = 1;
      i++;
    }
    if (sat)
      for (uint64_t i = 0; i < ntsets; i++) w[i] = (uint16_t)((w[i] + 1) / 2);
  }
  printf("END %d %d %d size %d best_unc %lld it %llu\n", V, K, T, nb, (long long)best_unc,
         (unsigned long long)it);
  return 0;
}

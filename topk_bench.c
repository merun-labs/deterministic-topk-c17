/*
 * topk_bench.c — Reproducible ISO C17 Artifact for ZND-13
 * "Deterministic Top-k Selection with Total Lexicographic Tie-Breaking
 *  in L1D Cache: Exposing Cross-Libc qsort Instability and O(N log k) Crossovers"
 *
 * Author:  R. Morbeck (Merun Labs, Brasilia, DF, Brazil)
 * ORCID:   0009-0009-8291-4263
 * License: MIT
 */

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#define _CRT_SECURE_NO_WARNINGS

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <windows.h>
#else
  #include <pthread.h>
  #include <sched.h>
  #include <time.h>
#endif

#if defined(_MSC_VER)
  #define NOINLINE __declspec(noinline)
#else
  #define NOINLINE __attribute__((noinline))
#endif

static volatile uint64_t g_sink = 0;

/* --- Portable Timer + Core-2 Pinning --- */
#ifdef _WIN32
static double g_qpc_ns = 0.0;
static void timer_init(void) {
    LARGE_INTEGER f; QueryPerformanceFrequency(&f);
    g_qpc_ns = 1e9 / (double)f.QuadPart;
}
static inline double now_ns(void) {
    LARGE_INTEGER c; QueryPerformanceCounter(&c);
    return (double)c.QuadPart * g_qpc_ns;
}
static int pin_core2(void) {
    DWORD_PTR pm = 0, sm = 0;
    if (GetProcessAffinityMask(GetCurrentProcess(), &pm, &sm) && (pm & ((DWORD_PTR)1u << 2)))
        return SetThreadAffinityMask(GetCurrentThread(), (DWORD_PTR)1u << 2) != 0 ? 2 : -1;
    return SetThreadAffinityMask(GetCurrentThread(), (DWORD_PTR)1u) != 0 ? 0 : -1;
}
#else
static void timer_init(void) {}
static inline double now_ns(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}
static int pin_core2(void) {
    cpu_set_t s; CPU_ZERO(&s); CPU_SET(2, &s);
    if (pthread_setaffinity_np(pthread_self(), sizeof(s), &s) == 0) return 2;
    CPU_ZERO(&s); CPU_SET(0, &s);
    return pthread_setaffinity_np(pthread_self(), sizeof(s), &s) == 0 ? 0 : -1;
}
#endif

/* --- Non-Parametric Stats --- */
static int cmp_dbl(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da > db) - (da < db);
}
static double pct_sorted(const double *s, size_t n, double p) {
    double idx = p * (double)(n - 1u);
    size_t lo = (size_t)idx, hi = (lo + 1u < n) ? lo + 1u : lo;
    double frac = idx - (double)lo;
    return s[lo] * (1.0 - frac) + s[hi] * frac;
}
static uint64_t splitmix64(uint64_t *st) {
    uint64_t z = (*st += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void boot_ci95(const double *vals, size_t n, double *lo, double *hi) {
    enum { B = 4000 };
    static double meds[B];
    double tmp[64];
    uint64_t rng = 0x243f6a8885a308d3ULL;
    for (int b = 0; b < B; ++b) {
        for (size_t i = 0; i < n; ++i) tmp[i] = vals[splitmix64(&rng) % n];
        qsort(tmp, n, sizeof(double), cmp_dbl);
        meds[b] = pct_sorted(tmp, n, 0.50);
    }
    qsort(meds, B, sizeof(double), cmp_dbl);
    *lo = pct_sorted(meds, B, 0.025);
    *hi = pct_sorted(meds, B, 0.975);
}
static double exact_wilcoxon_p(const double *ratios, size_t n) {
    double d[32], ranks[32], absd[32];
    for (size_t i = 0; i < n; ++i) {
        d[i] = log(ratios[i] > 1e-12 ? ratios[i] : 1e-12);
        absd[i] = fabs(d[i]);
    }
    for (size_t i = 0; i < n; ++i) {
        int lt = 0, eq = 0;
        for (size_t j = 0; j < n; ++j) {
            if (absd[j] < absd[i]) lt++;
            else if (absd[j] == absd[i]) eq++;
        }
        ranks[i] = (double)lt + 0.5 * (double)(eq + 1);
    }
    double w_obs = 0.0, w_tot = 0.0;
    for (size_t i = 0; i < n; ++i) { w_tot += ranks[i]; if (d[i] > 0.0) w_obs += ranks[i]; }
    double t_obs = fabs(w_obs - 0.5 * w_tot);
    uint32_t total = 1u << (unsigned)n, ge = 0;
    for (uint32_t m = 0; m < total; ++m) {
        double wp = 0.0;
        for (size_t i = 0; i < n; ++i) if ((m >> i) & 1u) wp += ranks[i];
        if (fabs(wp - 0.5 * w_tot) >= t_obs - 1e-12) ge++;
    }
    return (double)ge / (double)total;
}
static double cliffs_delta(const double *a, const double *b, size_t n) {
    int64_t gt = 0, lt = 0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            if (a[i] > b[j]) gt++;
            else if (a[i] < b[j]) lt++;
        }
    return (double)(gt - lt) / (double)(n * n);
}

/* --- Top-k Data Structures (8 bytes/item; strict total order: score DESC, id ASC) --- */
typedef struct {
    int32_t  score;
    uint32_t id;
} item_t;

/* Strict total order: returns 1 if a is strictly BETTER than b (higher score, or equal score & smaller id) */
static inline int item_better(item_t a, item_t b) {
    return (a.score > b.score) || (a.score == b.score && a.id < b.id);
}

/* Naive score-only qsort comparator (UNSTABLE across MSVC vs glibc!) */
static int cmp_item_naive(const void *pa, const void *pb) {
    const item_t *a = (const item_t *)pa, *b = (const item_t *)pb;
    return (b->score > a->score) - (b->score < a->score);
}

/* Total lexicographic comparator (bit-exact across ALL libc implementations) */
static int cmp_item_total(const void *pa, const void *pb) {
    const item_t *a = (const item_t *)pa, *b = (const item_t *)pb;
    if (a->score != b->score) return (b->score > a->score) ? 1 : -1;
    return (a->id > b->id) - (a->id < b->id);
}

static uint64_t hash_items(const item_t *a, size_t k) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < k; ++i) {
        h ^= (uint64_t)(uint32_t)a[i].score; h *= 1099511628211ULL;
        h ^= (uint64_t)a[i].id;              h *= 1099511628211ULL;
    }
    return h;
}

#define N_ITEMS 65536u
#define MAX_K   256u
static item_t g_src[N_ITEMS];
static item_t g_scratch[N_ITEMS];
static item_t g_out_q[MAX_K];
static item_t g_out_h[MAX_K];

/* Baseline: Full qsort with total lexicographic comparator */
NOINLINE void topk_qsort_total(const item_t *in, size_t n, item_t *out, size_t k) {
    memcpy(g_scratch, in, n * sizeof(item_t));
    qsort(g_scratch, n, sizeof(item_t), cmp_item_total);
    memcpy(out, g_scratch, k * sizeof(item_t));
}

/* Candidate: Zero-malloc, L1D-resident Deterministic Min-Heap Top-k (O(N log k), < 2.1 KiB stack) */
static inline void sift_down_min(item_t *h, size_t k, size_t idx) {
    /* Min-heap keeps the WORST element of the current top-k at h[0] */
    for (;;) {
        size_t l = (idx << 1) + 1u;
        if (l >= k) break;
        size_t r = l + 1u;
        /* Pick the worse child (not better) */
        size_t worst = (r < k && item_better(h[l], h[r])) ? r : l;
        if (item_better(h[idx], h[worst])) {
            item_t tmp = h[idx]; h[idx] = h[worst]; h[worst] = tmp;
            idx = worst;
        } else {
            break;
        }
    }
}

NOINLINE void topk_minheap_det(const item_t *in, size_t n, item_t *out, size_t k) {
    /* Fail-closed stack-bound guard: prevent stack-buffer-overflow when k > MAX_K or k > n */
    if (k == 0u || k > MAX_K || k > n) return;
    /* Stack buffer <= 256 * 8 = 2048 B (< 4096 B Windows __chkstk threshold!) */
    item_t heap[MAX_K];
    for (size_t i = 0; i < k; ++i) heap[i] = in[i];
    for (size_t i = k / 2u; i > 0; --i) sift_down_min(heap, k, i - 1u);

    /* Fast scan: 99%+ elements fail the root threshold check in 1 comparison */
    for (size_t i = k; i < n; ++i) {
        item_t cur = in[i];
        if (item_better(cur, heap[0])) {
            heap[0] = cur;
            sift_down_min(heap, k, 0);
        }
    }

    /* Extract in exact descending total order (best at out[0]) via heap-sort in-place */
    for (size_t rem = k; rem > 0; --rem) {
        out[rem - 1u] = heap[0];
        heap[0] = heap[rem - 1u];
        if (rem > 1u) sift_down_min(heap, rem - 1u, 0);
    }
}

static void init_data(void) {
    uint64_t st = 0x243f6a8885a308d3ULL;
    for (size_t i = 0; i < N_ITEMS; ++i) {
        /* Quantized scores [0..4095] intentionally creating frequent ties */
        g_src[i].score = (int32_t)(splitmix64(&st) & 4095u);
        g_src[i].id    = (uint32_t)i;
    }
}

static void run_tie_instability_probe(void) {
    enum { TN = 1024, TK = 32 };
    item_t arr[TN], a1[TN], a2[TN], h_out[TK];
    uint64_t st = 0x9988776655443322ULL;
    for (size_t i = 0; i < TN; ++i) {
        arr[i].score = (int32_t)(splitmix64(&st) & 15u); /* heavy ties: only 16 distinct scores */
        arr[i].id    = (uint32_t)i;
    }
    memcpy(a1, arr, sizeof(arr));
    memcpy(a2, arr, sizeof(arr));
    qsort(a1, TN, sizeof(item_t), cmp_item_naive);
    qsort(a2, TN, sizeof(item_t), cmp_item_total);
    topk_minheap_det(arr, TN, h_out, TK);

    uint64_t h_naive = hash_items(a1, TK);
    uint64_t h_total = hash_items(a2, TK);
    uint64_t h_heap  = hash_items(h_out, TK);
    printf("TIE_PROBE N=%d k=%d | naive_qsort_hash=0x%016llx | total_qsort_hash=0x%016llx | minheap_det_hash=0x%016llx | DET_EXACT=%s | NAIVE_DIFF=%s\n",
           TN, TK,
           (unsigned long long)h_naive, (unsigned long long)h_total, (unsigned long long)h_heap,
           (h_total == h_heap) ? "PASS" : "FAIL",
           (h_naive != h_total) ? "YES" : "NO");
    if (h_total != h_heap) exit(2);
}

static void bench_k(size_t k) {
    topk_qsort_total(g_src, N_ITEMS, g_out_q, k);
    topk_minheap_det(g_src, N_ITEMS, g_out_h, k);
    if (memcmp(g_out_q, g_out_h, k * sizeof(item_t)) != 0) {
        fprintf(stderr, "PARITY FAIL k=%zu\n", k);
        exit(2);
    }
    uint64_t h = hash_items(g_out_h, k);

    enum { R = 15 };
    int batch = (k <= 32u) ? 4 : 2;
    double ta[R], tb[R], rat[R];
    for (int w = 0; w < 2; ++w) {
        topk_qsort_total(g_src, N_ITEMS, g_out_q, k);
        topk_minheap_det(g_src, N_ITEMS, g_out_h, k);
        g_sink ^= hash_items(g_out_h, k);
    }
    for (int r = 0; r < R; ++r) {
        double t0 = now_ns();
        for (int b = 0; b < batch; ++b) { topk_qsort_total(g_src, N_ITEMS, g_out_q, k); g_sink ^= g_out_q[0].id; }
        double t1 = now_ns();
        for (int b = 0; b < batch; ++b) { topk_minheap_det(g_src, N_ITEMS, g_out_h, k); g_sink ^= g_out_h[0].id; }
        double t2 = now_ns();
        for (int b = 0; b < batch; ++b) { topk_minheap_det(g_src, N_ITEMS, g_out_h, k); g_sink ^= g_out_h[0].id; }
        double t3 = now_ns();
        for (int b = 0; b < batch; ++b) { topk_qsort_total(g_src, N_ITEMS, g_out_q, k); g_sink ^= g_out_q[0].id; }
        double t4 = now_ns();
        ta[r] = ((t1 - t0) + (t4 - t3)) / (2.0 * batch);
        tb[r] = ((t2 - t1) + (t3 - t2)) / (2.0 * batch);
        rat[r] = ta[r] / tb[r];
    }
    double sa[R], sb[R], sr[R];
    memcpy(sa, ta, sizeof(ta)); memcpy(sb, tb, sizeof(tb)); memcpy(sr, rat, sizeof(rat));
    qsort(sa, R, sizeof(double), cmp_dbl);
    qsort(sb, R, sizeof(double), cmp_dbl);
    qsort(sr, R, sizeof(double), cmp_dbl);
    double med_a = pct_sorted(sa, R, 0.50), med_b = pct_sorted(sb, R, 0.50), med_r = pct_sorted(sr, R, 0.50);
    double riqr = 100.0 * (pct_sorted(sr, R, 0.75) - pct_sorted(sr, R, 0.25)) / med_r;
    double lo = 0.0, hi = 0.0; boot_ci95(rat, R, &lo, &hi);
    double pval = exact_wilcoxon_p(rat, R);
    double cd = cliffs_delta(ta, tb, R);
    printf("TOPK k=%3zu (heap=%4zu B) | qsort=%8.2f us | heap=%7.2f us | speedup=%6.2fx [%6.2f, %6.2f] | rIQR=%5.2f%% | p=%.2e | d=%+.2f | hash=0x%08x | %s\n",
           k, k * sizeof(item_t), med_a / 1000.0, med_b / 1000.0, med_r, lo, hi, riqr, pval, cd,
           (unsigned)(h & 0xFFFFFFFFu), riqr <= 5.0 ? "PASS" : "NOISY");
}

int main(void) {
    timer_init();
    int core = pin_core2();
    init_data();
    printf("DETERMINISTIC_TOPK v1.1 | pinned_core=%d | N=%u | rounds=15\n", core, (unsigned)N_ITEMS);
    run_tie_instability_probe();
    const size_t ks[] = { 1, 4, 8, 16, 32, 64, 128, 256 };
    for (size_t i = 0; i < sizeof(ks) / sizeof(ks[0]); ++i) bench_k(ks[i]);
    printf("PARITY_ALL_OK | SINK=0x%016llx\n", (unsigned long long)g_sink);
    return 0;
}

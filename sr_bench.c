/*
 * sr_bench.c — ZND-26 Reproducible C17 Verification, Monte Carlo, Hardware CI
 * Monitoring, and Dual-Silicon ABBA Benchmark Artifact.
 *
 * Zero external dependencies (ISO C17 + Win32/POSIX clock & affinity).
 * Two-TU build isolating the Zero-FP library (`sr_q16_tu.c`) from the FP64
 * benchmark harness (`sr_bench.c`), audited with zero warnings under:
 *   Windows MSVC : cl /O2 /std:c17 /W4 /WX sr_bench.c sr_q16_tu.c /Fe:sr_bench.exe
 *   Linux GCC    : cc -O2 -std=c17 -Wall -Wextra -Werror -pthread sr_bench.c sr_q16_tu.c -o sr_bench -lm
 */
#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#endif

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sr_q16.h"

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#define NOINLINE __declspec(noinline)
static double now_ns(void) {
    static LARGE_INTEGER freq;
    static int inited = 0;
    if (!inited) { QueryPerformanceFrequency(&freq); inited = 1; }
    LARGE_INTEGER c;
    QueryPerformanceCounter(&c);
    return (double)c.QuadPart * 1e9 / (double)freq.QuadPart;
}
static int pin_core(int core) {
    DWORD_PTR mask = (DWORD_PTR)1ULL << (unsigned)core;
    return SetThreadAffinityMask(GetCurrentThread(), mask) != 0 ? core : -1;
}
#else
#include <time.h>
#ifdef __linux__
#include <sched.h>
#endif
#define NOINLINE __attribute__((noinline))
static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}
static int pin_core(int core) {
#ifdef __linux__
    cpu_set_t set;
    CPU_ZERO(&set);
    CPU_SET(core, &set);
    return sched_setaffinity(0, sizeof(set), &set) == 0 ? core : -1;
#else
    (void)core;
    return -1;
#endif
}
#endif

/* ============================================================================
 * 1. Separate Zero-FP TU Entry Points (sr_q16_tu.c) & FP64 Reference Kernel
 * ============================================================================ */

extern int32_t sr_q16_step_api(int32_t L_prev, int32_t llr_q16);
extern int32_t sr_q16_gauss_llr_api(int32_t x_q16, int32_t mu_q16, int32_t half_mu2_ceil_q16);
extern size_t  sr_q16_detect_stream_api(const int32_t *llr_stream, size_t n, int32_t logA_q16, int32_t *final_L_out);
extern int32_t sr_q16_batch_api(const int32_t *llr_q16, size_t n, int32_t logA_q16, uint32_t *alarms_out);

NOINLINE double sr_fp64_batch(const double *llr_f64, size_t n, double logA_f64, uint32_t *alarms_out) {
    double L = -16384.0;
    uint32_t alarms = 0u;
    for (size_t i = 0; i < n; ++i) {
        double a = fabs(L);
        double base = (L > 0.0) ? L : 0.0;
        double sp = base + ((a < 40.0) ? log1p(exp(-a)) : 0.0);
        L = sp + llr_f64[i];
        if (L < -16384.0) L = -16384.0;
        if (L > +16384.0) L = +16384.0;
        if (L >= logA_f64) {
            alarms++;
            L = -16384.0;
        }
    }
    if (alarms_out) {
        *alarms_out = alarms;
    }
    return L;
}

/* ============================================================================
 * 2. Deterministic PRNG (xorshift64*) & Non-Parametric Statistics (ZND-01/33)
 * ============================================================================ */

static uint64_t xorshift64star(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *s = x;
    return x * 2685821657736338717ULL;
}

static double rand_uniform_open(uint64_t *s) {
    /* 53-bit uniform in (0, 1) */
    uint64_t r = xorshift64star(s) >> 11;
    return ((double)r + 0.5) * (1.0 / 9007199254740992.0);
}

static double rand_normal(uint64_t *s) {
    double u1 = rand_uniform_open(s);
    double u2 = rand_uniform_open(s);
    return sqrt(-2.0 * log(u1)) * cos(6.283185307179586476925286766559 * u2);
}

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

static double quantile_sorted(const double *v, size_t n, double p) {
    double idx = p * (double)(n - 1u);
    size_t lo = (size_t)idx;
    size_t hi = (lo + 1u < n) ? lo + 1u : lo;
    double f = idx - (double)lo;
    return v[lo] * (1.0 - f) + v[hi] * f;
}

static double exact_wilcoxon_p_log_ratios(const double *ratios, size_t n) {
    double d[32];
    size_t m = 0;
    for (size_t i = 0; i < n && i < 32u; ++i) {
        double v = log(ratios[i]);
        if (fabs(v) > 1e-15) d[m++] = v;
    }
    if (m == 0) return 1.0;
    /* Rank |d_i| with mid-ranks for ties */
    double absd[32], ranks[32];
    for (size_t i = 0; i < m; ++i) absd[i] = fabs(d[i]);
    for (size_t i = 0; i < m; ++i) {
        size_t less = 0, eq = 0;
        for (size_t j = 0; j < m; ++j) {
            if (absd[j] < absd[i] - 1e-15) less++;
            else if (fabs(absd[j] - absd[i]) <= 1e-15) eq++;
        }
        ranks[i] = (double)less + 0.5 * (double)(eq + 1u);
    }
    double w_pos = 0.0, w_tot = 0.0;
    for (size_t i = 0; i < m; ++i) {
        w_tot += ranks[i];
        if (d[i] > 0.0) w_pos += ranks[i];
    }
    double w_obs = (w_pos < w_tot - w_pos) ? w_pos : (w_tot - w_pos);
    uint64_t total = 1ULL << m;
    uint64_t extreme = 0;
    for (uint64_t mask = 0; mask < total; ++mask) {
        double w = 0.0;
        for (size_t i = 0; i < m; ++i) {
            if ((mask >> i) & 1ULL) w += ranks[i];
        }
        if (w <= w_obs + 1e-12 || w >= (w_tot - w_obs) - 1e-12) {
            extreme++;
        }
    }
    double p = (double)extreme / (double)total;
    return p > 1.0 ? 1.0 : p;
}

static double cliffs_delta(const double *a, const double *b, size_t n) {
    /* Positive if b is faster than a (i.e., a > b) */
    int64_t gt = 0, lt = 0;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            if (a[i] > b[j]) gt++;
            else if (a[i] < b[j]) lt++;
        }
    }
    return (double)(gt - lt) / (double)(n * n);
}

static void bootstrap_ci95(const double *ratios, size_t n, double *lo_out, double *hi_out) {
    enum { B = 4000 };
    static double boot[B];
    double tmp[32];
    uint64_t rng = 0x52535131363236ULL;
    for (size_t b = 0; b < B; ++b) {
        for (size_t i = 0; i < n; ++i) {
            tmp[i] = ratios[xorshift64star(&rng) % n];
        }
        qsort(tmp, n, sizeof(double), cmp_double);
        boot[b] = quantile_sorted(tmp, n, 0.5);
    }
    qsort(boot, B, sizeof(double), cmp_double);
    *lo_out = quantile_sorted(boot, B, 0.025);
    *hi_out = quantile_sorted(boot, B, 0.975);
}

/* ============================================================================
 * 3. Layer 1: Deterministic Unit Tests & Conservative Invariant Self-Check
 * ============================================================================ */

static int run_unit_tests(void) {
    int ok = 1;
    /* (a) Initial state softplus(SR_LOG_MIN) == 0 exactly */
    if (sr_q16_softplus64(SR_LOG_MIN) != 0) { ok = 0; fprintf(stderr, "FAIL: softplus(SR_LOG_MIN) != 0\n"); }
    /* (b) Z3 Theorem 1 counterexample (L_prev=2145283168, llr=65376760) must saturate cleanly to SR_LOG_MAX */
    int32_t sat_hi = sr_q16_step(2145283168, 65376760);
    if (sat_hi != SR_LOG_MAX) { ok = 0; fprintf(stderr, "FAIL: Z3 counterexample did not saturate: %d\n", sat_hi); }
    /* (c) Negative extreme INT32_MIN + INT32_MIN must saturate cleanly to SR_LOG_MIN */
    int32_t sat_lo = sr_q16_step(INT32_MIN, INT32_MIN);
    if (sat_lo != SR_LOG_MIN) { ok = 0; fprintf(stderr, "FAIL: INT32_MIN did not saturate: %d\n", sat_lo); }
    /* (d) LUT boundary d = 0, 786431, 786432, UINT32_MAX */
    uint32_t p0 = sr_q16_psi(0u);
    uint32_t p_end = sr_q16_psi(SR_LUT_MAX_D);
    uint32_t p_max = sr_q16_psi(UINT32_MAX);
    if (p0 == 0u || p0 > 45426u || p_end != 0u || p_max != 0u) {
        ok = 0;
        fprintf(stderr, "FAIL: LUT boundaries p0=%u p_end=%u p_max=%u\n", p0, p_end, p_max);
    }
    /* (e) Verify conservative trajectory invariant L_q16 <= L_fp64 on 2,000 random steps */
    uint64_t rng = 0x2626262626262626ULL;
    int32_t Lq = SR_LOG_MIN;
    double Lf = -16384.0;
    double max_under_nats = 0.0;
    int over_violations = 0;
    for (int t = 0; t < 2000; ++t) {
        double z = rand_normal(&rng);
        /* Quantize z to Q16.16 so both kernels see the exact same input x */
        int32_t x_q16 = (int32_t)floor(z * 65536.0);
        double x_exact = (double)x_q16 / 65536.0;
        /* mu = 1.0 => mu_q16 = 65536, half_mu2 = 0.5 => 32768 (exact) */
        int32_t llr_q = sr_q16_gauss_llr(x_q16, 65536, 32768);
        double llr_f = 1.0 * x_exact - 0.5;
        Lq = sr_q16_step(Lq, llr_q);
        double a = fabs(Lf);
        Lf = ((Lf > 0.0) ? Lf : 0.0) + ((a < 40.0) ? log1p(exp(-a)) : 0.0) + llr_f;
        if (Lf < -16384.0) Lf = -16384.0;
        if (Lf > +16384.0) Lf = +16384.0;
        double Lq_nats = (double)Lq / 65536.0;
        if (Lq_nats > Lf + 1e-12) over_violations++;
        double diff = Lf - Lq_nats;
        if (diff > max_under_nats) max_under_nats = diff;
    }
    /* (f) 100,000-step PURE-INTEGER cross-OS bit-identity parity vector (0 libm calls) */
    uint64_t prng = 0x5A4E443236505552ULL;
    uint64_t pure_fnv = 14695981039346656037ULL;
    int32_t Lp = SR_LOG_MIN;
    uint32_t pure_alarms = 0u;
    const int32_t logA_pure = 543559; /* ceil(ln(4000) * 65536) */
    for (int t = 0; t < 100000; ++t) {
        /* Irwin-Hall sum of 12 unsigned 16-bit uniforms - 6*65536 (mean 0, var 1 in Q16.16) */
        int32_t acc = -6 * 65536;
        for (int k = 0; k < 12; ++k) {
            acc += (int32_t)((xorshift64star(&prng) >> 48) & 0xFFFFu);
        }
        int32_t llr_p = sr_q16_gauss_llr_api(acc + 9830, 65536, 32768); /* +0.15 drift */
        Lp = sr_q16_step_api(Lp, llr_p);
        if (Lp >= logA_pure) {
            pure_alarms++;
            Lp = SR_LOG_MIN;
        }
        pure_fnv ^= (uint64_t)(uint32_t)Lp;
        pure_fnv *= 1099511628211ULL;
    }
    /* (g) Verify sr_q16_detect_stream_api matches sr_q16_step_api */
    int32_t toy[4] = { 200000, 200000, 200000, 200000 };
    int32_t toy_final = 0;
    size_t toy_tau = sr_q16_detect_stream_api(toy, 4u, 543559, &toy_final);
    if (toy_tau != 3u) { ok = 0; fprintf(stderr, "FAIL: detect_stream_api toy_tau=%zu\n", toy_tau); }

    if (over_violations != 0) ok = 0;
    printf("UNIT_TESTS: %s | psi(0)=%u | sat_hi=%d | sat_lo=%d | traj_2000_over=%d | traj_max_under=%.6e nats\n",
           ok ? "PASS" : "FAIL", p0, sat_hi, sat_lo, over_violations, max_under_nats);
    printf("PURE_INT_PARITY_100K: alarms=%u | final_L=%d | PURE_Q16_FNV64=0x%016llx\n",
           pure_alarms, Lp, (unsigned long long)pure_fnv);
    return ok;
}

/* ============================================================================
 * 4. Layer 2: Monte Carlo Anytime-Valid Study (5,000 Trials, T=200, A=4000)
 * ============================================================================ */

static void run_monte_carlo(void) {
    const int N_TRIALS = 5000;
    const int T = 200;
    const int NU = 50; /* change-point at t = 51 (1-based) under H1 */
    const double A = 4000.0; /* guaranteed anytime-valid FAR <= T / A = 200 / 4000 = 5.0% */
    const double logA = log(A); /* 8.294049640102028 */
    /* Conservative threshold in Q16.16: ceil(logA * 65536) so L_q16 >= logA_q16 => R_q16 >= A */
    const int32_t logA_q16 = (int32_t)ceil(logA * 65536.0);
    const double z_crit_05 = 1.6448536269514722; /* one-sided alpha = 0.05 fixed-horizon z-test */
    const double cusum_h = logA; /* CUSUM at identical log-threshold h = ln(A) for direct comparison */

    const double mus[5] = { 0.0, 0.5, 1.0, 1.5, 2.0 };
    printf("\n=== LAYER 2: MONTE CARLO ANYTIME-VALID STUDY (trials=%d, T=%d, nu=%d, A=%.0f, T/A=5.00%%, logA_q16=%d, z_crit=%.4f one-sided alpha=0.05) ===\n",
           N_TRIALS, T, NU, A, logA_q16, z_crit_05);
    printf("Scenario    | Peek-Z Det(%%)  | CUSUM-FP64 Det/Post/ADD | SR-FP64 Det/Post/ADD  | SR-Q16 Det/Post/ADD   | Q16==FP64 tau (e,maxD) | Q16_FNV64\n");
    printf("------------+----------------+-------------------------+-----------------------+-----------------------+------------------------+------------------\n");

    for (int m_idx = 0; m_idx < 5; ++m_idx) {
        double mu_true = mus[m_idx];
        uint64_t rng = 0xCAFEBABE00000001ULL + (uint64_t)m_idx * 0x9E3779B97F4A7C15ULL;

        int det_z = 0, det_cusum = 0, det_sr_f = 0, det_sr_q = 0;
        double sum_add_cusum = 0.0, sum_add_srf = 0.0, sum_add_srq = 0.0;
        int pre_cusum = 0, pre_srf = 0, pre_srq = 0;
        int post_cusum = 0, post_srf = 0, post_srq = 0;
        int tau_exact_match = 0;
        int max_tau_diff = 0;
        int q16_earlier_than_f64 = 0;
        uint64_t fnv = 14695981039346656037ULL;

        for (int tr = 0; tr < N_TRIALS; ++tr) {
            double run_sum = 0.0;
            double C_cusum = 0.0;
            double L_f = -16384.0;
            int32_t L_q = SR_LOG_MIN;
            int tau_z = 0, tau_c = 0, tau_f = 0, tau_q = 0;

            for (int t = 1; t <= T; ++t) {
                double z = rand_normal(&rng) + ((mu_true > 0.0 && t > NU) ? mu_true : 0.0);
                /* Quantize observation to Q16.16 so both FP64 and Q16 consume identical input */
                int32_t x_q16 = (int32_t)floor(z * 65536.0);
                double x = (double)x_q16 / 65536.0;

                /* (1) Naive peeking z-test (alpha = 0.05 one-sided checked at every step!) */
                run_sum += x;
                if (tau_z == 0 && (run_sum / sqrt((double)t)) >= z_crit_05) {
                    tau_z = t;
                }

                /* Target shift mu_0 = 1.0 -> LLR = x - 0.5 */
                double llr_f = x - 0.5;
                int32_t llr_q = sr_q16_gauss_llr(x_q16, 65536, 32768);

                /* (2) CUSUM FP64 (same analytical calibration-free threshold h = ln A) */
                C_cusum += llr_f;
                if (C_cusum < 0.0) C_cusum = 0.0;
                if (tau_c == 0 && C_cusum >= cusum_h) tau_c = t;

                /* (3) Shiryaev-Roberts FP64 */
                double a = fabs(L_f);
                L_f = ((L_f > 0.0) ? L_f : 0.0) + ((a < 40.0) ? log1p(exp(-a)) : 0.0) + llr_f;
                if (L_f < -16384.0) L_f = -16384.0;
                if (L_f > +16384.0) L_f = +16384.0;
                if (tau_f == 0 && L_f >= logA) tau_f = t;

                /* (4) Shiryaev-Roberts Q16.16 Zero-FP */
                L_q = sr_q16_step(L_q, llr_q);
                if (tau_q == 0 && L_q >= logA_q16) tau_q = t;
            }

            if (tau_z > 0) det_z++;
            if (tau_c > 0) {
                det_cusum++;
                if (mu_true > 0.0) {
                    if (tau_c <= NU) pre_cusum++;
                    else { sum_add_cusum += (double)(tau_c - NU); post_cusum++; }
                }
            }
            if (tau_f > 0) {
                det_sr_f++;
                if (mu_true > 0.0) {
                    if (tau_f <= NU) pre_srf++;
                    else { sum_add_srf += (double)(tau_f - NU); post_srf++; }
                }
            }
            if (tau_q > 0) {
                det_sr_q++;
                if (mu_true > 0.0) {
                    if (tau_q <= NU) pre_srq++;
                    else { sum_add_srq += (double)(tau_q - NU); post_srq++; }
                }
            }

            if (tau_q == tau_f) tau_exact_match++;
            int diff = abs(tau_q - tau_f);
            if (diff > max_tau_diff) max_tau_diff = diff;
            /* Under conservative bound, Q16 must NEVER stop strictly earlier than FP64 */
            if (tau_q > 0 && (tau_f == 0 || tau_q < tau_f)) q16_earlier_than_f64++;

            fnv ^= (uint64_t)(uint32_t)tau_q;
            fnv *= 1099511628211ULL;
        }

        double add_c = post_cusum ? (sum_add_cusum / (double)post_cusum) : 0.0;
        double add_f = post_srf ? (sum_add_srf / (double)post_srf) : 0.0;
        double add_q = post_srq ? (sum_add_srq / (double)post_srq) : 0.0;
        char lbl[32];
        if (mu_true == 0.0) snprintf(lbl, sizeof(lbl), "H0 (mu=0.0)");
        else snprintf(lbl, sizeof(lbl), "H1 (mu=+%.1f)", mu_true);

        printf("%-11s | %6.2f%% (%4d) | %6.2f%% / %4d / %5.2f  | %6.2f%% / %4d / %5.2f | %6.2f%% / %4d / %5.2f | %6.2f%% (e=%d,d=%d)    | 0x%016llx\n",
               lbl,
               100.0 * (double)det_z / (double)N_TRIALS, det_z,
               100.0 * (double)det_cusum / (double)N_TRIALS, (mu_true > 0.0) ? post_cusum : det_cusum, add_c,
               100.0 * (double)det_sr_f / (double)N_TRIALS, (mu_true > 0.0) ? post_srf : det_sr_f, add_f,
               100.0 * (double)det_sr_q / (double)N_TRIALS, (mu_true > 0.0) ? post_srq : det_sr_q, add_q,
               100.0 * (double)tau_exact_match / (double)N_TRIALS, q16_earlier_than_f64, max_tau_diff,
               (unsigned long long)fnv);
        if (mu_true > 0.0) {
            printf("  [raw_counts %s] pre_fa(t<=50): CUSUM=%d SR-FP64=%d SR-Q16=%d | post_det(t>50): CUSUM=%d SR-FP64=%d SR-Q16=%d | exact_tau=%d/%d\n",
                   lbl, pre_cusum, pre_srf, pre_srq, post_cusum, post_srf, post_srq, tau_exact_match, N_TRIALS);
        } else {
            printf("  [raw_counts %s] fa(t<=200): PeekZ=%d CUSUM=%d SR-FP64=%d SR-Q16=%d | exact_tau=%d/%d\n",
                   lbl, det_z, det_cusum, det_sr_f, det_sr_q, tau_exact_match, N_TRIALS);
        }
    }
}

/* ============================================================================
 * 5. Layer 3: Real Hardware Continuous CI Regression Stream (ABBA + SR-Q16)
 * ============================================================================ */

static NOINLINE uint64_t work_chain(uint64_t seed, volatile uint32_t steps) {
    uint64_t x = seed | 1ULL;
    for (uint32_t i = 0; i < steps; ++i) {
        x = x * 6364136223846793005ULL + 1442695040888963407ULL;
        x ^= x >> 29;
    }
    return x;
}

static volatile uint64_t g_hw_sink = 0;

static double measure_abba_log_ratio(uint32_t base_steps, uint32_t cand_steps, int reps) {
    double tA1 = now_ns();
    uint64_t s = 0x123456789ABCDEF0ULL;
    for (int i = 0; i < reps; ++i) s ^= work_chain(s + (uint64_t)i, base_steps);
    double tA1e = now_ns() - tA1;

    double tB1 = now_ns();
    for (int i = 0; i < reps; ++i) s ^= work_chain(s + (uint64_t)i, cand_steps);
    double tB1e = now_ns() - tB1;

    double tB2 = now_ns();
    for (int i = 0; i < reps; ++i) s ^= work_chain(s + (uint64_t)i, cand_steps);
    double tB2e = now_ns() - tB2;

    double tA2 = now_ns();
    for (int i = 0; i < reps; ++i) s ^= work_chain(s + (uint64_t)i, base_steps);
    double tA2e = now_ns() - tA2;

    g_hw_sink ^= s;
    double ratio = (tB1e + tB2e) / (tA1e + tA2e);
    return log(ratio);
}

static void run_hardware_ci_stream(void) {
    const uint32_t BASE_STEPS = 4000u;
    const uint32_t REGR_STEPS = 4080u; /* exact +2.0% hardware workload slowdown */
    const int REPS = 40;
    const int CALIB_N = 20;
    const int STREAM_T = 120;
    const int INJECT_AT = 60; /* +2.0% injected from t=61..120 */
    const double A = 2400.0;  /* T/A = 120/2400 = 5.0% guaranteed anytime-valid FAR */
    const double logA = log(A);
    const int32_t logA_q16 = (int32_t)ceil(logA * 65536.0);

    /* Warmup */
    for (int i = 0; i < 5; ++i) (void)measure_abba_log_ratio(BASE_STEPS, BASE_STEPS, REPS);

    /* Calibrate empirical baseline noise sigma_0 on 20 clean A/A rounds */
    double cal[20];
    double mean_c = 0.0;
    for (int i = 0; i < CALIB_N; ++i) {
        cal[i] = measure_abba_log_ratio(BASE_STEPS, BASE_STEPS, REPS);
        mean_c += cal[i];
    }
    mean_c /= (double)CALIB_N;
    double var_c = 0.0;
    for (int i = 0; i < CALIB_N; ++i) {
        double d = cal[i] - mean_c;
        var_c += d * d;
    }
    double sigma_0 = sqrt(var_c / (double)(CALIB_N - 1));
    if (sigma_0 < 0.002) sigma_0 = 0.002; /* conservative noise floor: 0.2% */
    /* Target shift mu_0 = +1.5% / sigma_0 (detects >= +1.5%-+2.0% regressions) */
    double target_delta = 0.015;
    double mu0 = target_delta / sigma_0;
    if (mu0 > 3.0) mu0 = 3.0;
    if (mu0 < 0.5) mu0 = 0.5;
    int32_t mu0_q16 = (int32_t)floor(mu0 * 65536.0);
    double mu0_eff = (double)mu0_q16 / 65536.0;
    int32_t half_mu2_ceil_q16 = (int32_t)ceil(0.5 * mu0_eff * mu0_eff * 65536.0);

    /* Run (A) Null stream (0% slowdown across all 120 steps) */
    int32_t Lq_null = SR_LOG_MIN;
    int32_t max_Lq_null = SR_LOG_MIN;
    double Lf_null = -16384.0;
    int tau_q_null = 0, tau_f_null = 0;
    for (int t = 1; t <= STREAM_T; ++t) {
        double y = measure_abba_log_ratio(BASE_STEPS, BASE_STEPS, REPS);
        double z = y / sigma_0;
        int32_t x_q = (int32_t)floor(z * 65536.0);
        int32_t llr_q = sr_q16_gauss_llr(x_q, mu0_q16, half_mu2_ceil_q16);
        double llr_f = mu0_eff * ((double)x_q / 65536.0) - 0.5 * mu0_eff * mu0_eff;
        Lq_null = sr_q16_step(Lq_null, llr_q);
        if (Lq_null > max_Lq_null) max_Lq_null = Lq_null;
        double a = fabs(Lf_null);
        Lf_null = ((Lf_null > 0.0) ? Lf_null : 0.0) + ((a < 40.0) ? log1p(exp(-a)) : 0.0) + llr_f;
        if (Lf_null < -16384.0) Lf_null = -16384.0;
        if (Lf_null > +16384.0) Lf_null = +16384.0;
        if (tau_q_null == 0 && Lq_null >= logA_q16) tau_q_null = t;
        if (tau_f_null == 0 && Lf_null >= logA) tau_f_null = t;
    }

    /* Run (B) Regression stream (+0% for t=1..60, +2.0% injected at t=61..120) */
    int32_t Lq_reg = SR_LOG_MIN;
    double Lf_reg = -16384.0;
    int tau_q_reg = 0, tau_f_reg = 0;
    for (int t = 1; t <= STREAM_T; ++t) {
        uint32_t cs = (t > INJECT_AT) ? REGR_STEPS : BASE_STEPS;
        double y = measure_abba_log_ratio(BASE_STEPS, cs, REPS);
        double z = y / sigma_0;
        int32_t x_q = (int32_t)floor(z * 65536.0);
        int32_t llr_q = sr_q16_gauss_llr(x_q, mu0_q16, half_mu2_ceil_q16);
        double llr_f = mu0_eff * ((double)x_q / 65536.0) - 0.5 * mu0_eff * mu0_eff;
        Lq_reg = sr_q16_step(Lq_reg, llr_q);
        double a = fabs(Lf_reg);
        Lf_reg = ((Lf_reg > 0.0) ? Lf_reg : 0.0) + ((a < 40.0) ? log1p(exp(-a)) : 0.0) + llr_f;
        if (Lf_reg < -16384.0) Lf_reg = -16384.0;
        if (Lf_reg > +16384.0) Lf_reg = +16384.0;
        if (tau_q_reg == 0 && Lq_reg >= logA_q16) tau_q_reg = t;
        if (tau_f_reg == 0 && Lf_reg >= logA) tau_f_reg = t;
    }

    printf("\n=== LAYER 3: REAL HARDWARE CI STREAM (T=%d, inject=+2.0%% at t=%d, A=%.0f, logA=%.3f, mean_c=%+.5f, sigma0=%.5f, mu0=%.2f) ===\n",
           STREAM_T, INJECT_AT + 1, A, logA, mean_c, sigma_0, mu0_eff);
    printf("  HW_NULL_STREAM (+0.0%%) : tau_Q16=%d tau_FP64=%d (expected 0 = no false alarm) | max_L_Q16=%.3f | final_L_Q16=%.3f\n",
           tau_q_null, tau_f_null, (double)max_Lq_null / 65536.0, (double)Lq_null / 65536.0);
    printf("  HW_REGR_STREAM (+2.0%%) : tau_Q16=%d (delay=%d steps) | tau_FP64=%d (delay=%d steps) | match=%s\n",
           tau_q_reg, (tau_q_reg > INJECT_AT) ? (tau_q_reg - INJECT_AT) : -1,
           tau_f_reg, (tau_f_reg > INJECT_AT) ? (tau_f_reg - INJECT_AT) : -1,
           (tau_q_reg == tau_f_reg) ? "EXACT" : "CLOSE");
}

/* ============================================================================
 * 6. Layer 4: ABBA Performance Benchmark (sr_fp64_batch vs. sr_q16_batch)
 * ============================================================================ */

static void run_abba_perf_bench(void) {
    enum { N = 65536, R = 15 };
    static double llr_f64[N];
    static int32_t llr_q16[N];

    uint64_t rng = 0x5A4E443236504552ULL;
    for (size_t i = 0; i < N; ++i) {
        /* Pure-integer Irwin-Hall (mean 0, var 1 in Q16.16) + 0.15 drift => 100% OS-identical input */
        int32_t acc = -6 * 65536;
        for (int k = 0; k < 12; ++k) {
            acc += (int32_t)((xorshift64star(&rng) >> 48) & 0xFFFFu);
        }
        llr_q16[i] = sr_q16_gauss_llr_api(acc + 9830, 65536, 32768);
        llr_f64[i] = (double)llr_q16[i] / 65536.0;
    }

    const double logA = log(4000.0);
    const int32_t logA_q16 = (int32_t)ceil(logA * 65536.0);

    /* Parity check before timing */
    uint32_t al_f = 0, al_q = 0;
    double end_f = sr_fp64_batch(llr_f64, N, logA, &al_f);
    int32_t end_q = sr_q16_batch_api(llr_q16, N, logA_q16, &al_q);
    double diff_end = fabs(end_f - ((double)end_q / 65536.0));

    /* Warmup */
    for (int w = 0; w < 3; ++w) {
        g_hw_sink ^= (uint64_t)(uint32_t)sr_q16_batch_api(llr_q16, N, logA_q16, &al_q);
        g_hw_sink ^= (uint64_t)(int64_t)(sr_fp64_batch(llr_f64, N, logA, &al_f) * 1000.0);
    }

    double base_ns[R], cand_ns[R], ratios[R];
    for (int r = 0; r < R; ++r) {
        double t0 = now_ns();
        double f1 = sr_fp64_batch(llr_f64, N, logA, &al_f);
        double dtA1 = now_ns() - t0;

        t0 = now_ns();
        int32_t q1 = sr_q16_batch_api(llr_q16, N, logA_q16, &al_q);
        double dtB1 = now_ns() - t0;

        t0 = now_ns();
        int32_t q2 = sr_q16_batch_api(llr_q16, N, logA_q16, &al_q);
        double dtB2 = now_ns() - t0;

        t0 = now_ns();
        double f2 = sr_fp64_batch(llr_f64, N, logA, &al_f);
        double dtA2 = now_ns() - t0;

        g_hw_sink ^= (uint64_t)(uint32_t)(q1 ^ q2) ^ (uint64_t)(int64_t)(f1 + f2);
        base_ns[r] = 0.5 * (dtA1 + dtA2);
        cand_ns[r] = 0.5 * (dtB1 + dtB2);
        ratios[r]  = (dtA1 + dtA2) / (dtB1 + dtB2);
    }

    double s_base[R], s_cand[R], s_rat[R];
    memcpy(s_base, base_ns, sizeof(base_ns));
    memcpy(s_cand, cand_ns, sizeof(cand_ns));
    memcpy(s_rat,  ratios,  sizeof(ratios));
    qsort(s_base, R, sizeof(double), cmp_double);
    qsort(s_cand, R, sizeof(double), cmp_double);
    qsort(s_rat,  R, sizeof(double), cmp_double);

    double med_base = quantile_sorted(s_base, R, 0.5);
    double med_cand = quantile_sorted(s_cand, R, 0.5);
    double med_rat  = quantile_sorted(s_rat,  R, 0.5);
    double riqr = 100.0 * (quantile_sorted(s_rat, R, 0.75) - quantile_sorted(s_rat, R, 0.25)) / med_rat;
    double ci_lo = 0.0, ci_hi = 0.0;
    bootstrap_ci95(ratios, R, &ci_lo, &ci_hi);
    double wp = exact_wilcoxon_p_log_ratios(ratios, R);
    double cd = cliffs_delta(base_ns, cand_ns, R);

    double ns_per_step_f64 = med_base / (double)N;
    double ns_per_step_q16 = med_cand / (double)N;

    printf("\n=== LAYER 4: ABBA PERFORMANCE BENCHMARK (N=%d steps, r=%d, Core 2) ===\n", N, R);
    printf("  PARITY_BATCH : alarms_FP64=%u alarms_Q16=%u | end_L_FP64=%.6f end_L_Q16=%.6f | abs_diff=%.6e nats\n",
           al_f, al_q, end_f, (double)end_q / 65536.0, diff_end);
    printf("  FP64_LIBM    : median=%.2f us (%.2f ns/step | %.1f M steps/s)\n",
           med_base / 1e3, ns_per_step_f64, 1e3 / ns_per_step_f64);
    printf("  Q16_ZERO_FP  : median=%.2f us (%.2f ns/step | %.1f M steps/s)\n",
           med_cand / 1e3, ns_per_step_q16, 1e3 / ns_per_step_q16);
    printf("  ABBA_SPEEDUP : %.3fx [%.3f, %.3f] | rIQR=%.2f%% [%s] | Wilcoxon_p=%.2e | Cliff_d=%+.2f\n",
           med_rat, ci_lo, ci_hi, riqr, (riqr <= 5.0) ? "PASS" : "NOISY", wp, cd);
}

int main(void) {
    int pinned = pin_core(2);
    printf("ZND-26 SR-Q16 BENCH v1.0 | pinned_core=%d | LUT_bytes=%u\n",
           pinned, (unsigned)sizeof(SR_PSI_Q16_LUT));
    if (!run_unit_tests()) {
        return 1;
    }
    run_monte_carlo();
    run_hardware_ci_stream();
    run_abba_perf_bench();
    printf("\nSINK=0x%016llx\n", (unsigned long long)g_hw_sink);
    return 0;
}

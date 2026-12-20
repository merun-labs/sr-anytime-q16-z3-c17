/*
 * sr_q16.h — Zero-FP Fixed-Point (Q16.16) Shiryaev-Roberts Change-Point Detector
 * Companion MIT artifact for ZND-26 (Merun Labs, R. Morbeck).
 *
 * Guarantees (machine-checked by verify_sr_z3.py):
 *   - 0 FP / 0 FMA / 0 DIV / 0 __chkstk / 0 EVEX instructions (ISA Gate clean).
 *   - Conservative LUT + ceiling-subtraction interpolation:
 *       psi_hat(d) <= ln(1 + exp(-d)) for ALL 786,433 Q16.16 inputs d in [0, 12.0].
 *   - Saturated int64->int32 log-SR update strictly bounded in [SR_LOG_MIN, SR_LOG_MAX]
 *     ([-16384.0, +16384.0] in Q16.16, covering R_t in [exp(-16384), exp(+16384)]).
 *   - Exact monotonicity in (L_prev, llr_q16), preserving E_0[tau_hat] >= E_0[tau] >= A
 *     and P_0(tau_hat <= T) <= T / A under arbitrary continuous peeking.
 */
#ifndef SR_Q16_H
#define SR_Q16_H

#include <stddef.h>
#include <stdint.h>
#include "sr_q16_lut.h"

#define SR_Q16_SHIFT   16
#define SR_Q16_ONE     65536
#define SR_LOG_MIN     (-1073741824)  /* -16384.0 in Q16.16; softplus(SR_LOG_MIN) == 0 */
#define SR_LOG_MAX     (+1073741824)  /* +16384.0 in Q16.16 */

/* Conservative lookup for psi(d) = ln(1 + exp(-d)) with d >= 0 in Q16.16 unsigned. */
static inline uint32_t sr_q16_psi(uint32_t d_u32) {
    if (d_u32 >= SR_LUT_MAX_D) {
        return 0u;
    }
    uint32_t idx  = d_u32 >> SR_LUT_STEP_SHIFT;
    uint32_t frac = d_u32 & ((1u << SR_LUT_STEP_SHIFT) - 1u);
    uint32_t y0   = (uint32_t)SR_PSI_Q16_LUT[idx];
    uint32_t y1   = (uint32_t)SR_PSI_Q16_LUT[idx + 1u];
    uint32_t delta = ((y0 - y1) * frac + ((1u << SR_LUT_STEP_SHIFT) - 1u)) >> SR_LUT_STEP_SHIFT;
    return y0 - delta;
}

/* Conservative softplus(u) = max(u, 0) + psi(|u|) in 64-bit signed Q16.16. */
static inline int64_t sr_q16_softplus64(int32_t u) {
    uint32_t au = (u < 0) ? (0u - (uint32_t)u) : (uint32_t)u;
    int64_t base = (u > 0) ? (int64_t)u : 0LL;
    return base + (int64_t)sr_q16_psi(au);
}

/* Saturated log-Shiryaev-Roberts step: L_t = clamp(softplus(L_{t-1}) + llr_t).
 * Initialize L_0 = SR_LOG_MIN (since softplus(SR_LOG_MIN) == 0, L_1 = llr_1 => R_1 = Lambda_1). */
static inline int32_t sr_q16_step(int32_t L_prev, int32_t llr_q16) {
    int64_t raw = sr_q16_softplus64(L_prev) + (int64_t)llr_q16;
    if (raw < (int64_t)SR_LOG_MIN) {
        raw = (int64_t)SR_LOG_MIN;
    } else if (raw > (int64_t)SR_LOG_MAX) {
        raw = (int64_t)SR_LOG_MAX;
    }
    return (int32_t)raw;
}

/* Conservative Gaussian LLR in Q16.16: floor((x * mu) / 2^16) - ceil(mu^2 / 2).
 * Uses strictly portable ISO C17 floor division (no right-shift of negative signed integers). */
static inline int32_t sr_q16_gauss_llr(int32_t x_q16, int32_t mu_q16, int32_t half_mu2_ceil_q16) {
    int64_t prod = (int64_t)x_q16 * (int64_t)mu_q16;
    int64_t term;
    if (prod >= 0) {
        term = (int64_t)((uint64_t)prod >> SR_Q16_SHIFT);
    } else {
        uint64_t mag = (uint64_t)(-(prod + 1LL)) + 1ULL;
        term = -(int64_t)((mag + 65535ULL) >> SR_Q16_SHIFT);
    }
    int64_t raw = term - (int64_t)half_mu2_ceil_q16;
    if (raw < (int64_t)SR_LOG_MIN) {
        raw = (int64_t)SR_LOG_MIN;
    } else if (raw > (int64_t)SR_LOG_MAX) {
        raw = (int64_t)SR_LOG_MAX;
    }
    return (int32_t)raw;
}

/* Stream detector: returns 1-based stopping time tau in [1..n] if L_t >= logA_q16, else 0. */
static inline size_t sr_q16_detect_stream(
    const int32_t *llr_stream,
    size_t n,
    int32_t logA_q16,
    int32_t *final_L_out
) {
    int32_t L = SR_LOG_MIN;
    size_t tau = 0;
    for (size_t t = 0; t < n; ++t) {
        L = sr_q16_step(L, llr_stream[t]);
        if (tau == 0 && L >= logA_q16) {
            tau = t + 1u;
        }
    }
    if (final_L_out) {
        *final_L_out = L;
    }
    return tau;
}

#endif /* SR_Q16_H */

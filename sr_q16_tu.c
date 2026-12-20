/*
 * sr_q16_tu.c — Dedicated Zero-FP Translation Unit for ZND-26
 * Compiles independently of the FP64 benchmark harness so static assembly
 * auditing (ZND-06 ISA Gate v1.2 `--strict`) inspects 100% of library symbols
 * with zero manual function filtering and zero LTO cross-contamination (ZND-08).
 */
#include "sr_q16.h"

int32_t sr_q16_step_api(int32_t L_prev, int32_t llr_q16) {
    return sr_q16_step(L_prev, llr_q16);
}

int32_t sr_q16_gauss_llr_api(int32_t x_q16, int32_t mu_q16, int32_t half_mu2_ceil_q16) {
    return sr_q16_gauss_llr(x_q16, mu_q16, half_mu2_ceil_q16);
}

size_t sr_q16_detect_stream_api(
    const int32_t *llr_stream,
    size_t n,
    int32_t logA_q16,
    int32_t *final_L_out
) {
    return sr_q16_detect_stream(llr_stream, n, logA_q16, final_L_out);
}

int32_t sr_q16_batch_api(
    const int32_t *llr_q16,
    size_t n,
    int32_t logA_q16,
    uint32_t *alarms_out
) {
    int32_t L = SR_LOG_MIN;
    uint32_t alarms = 0u;
    for (size_t i = 0; i < n; ++i) {
        L = sr_q16_step(L, llr_q16[i]);
        if (L >= logA_q16) {
            alarms++;
            L = SR_LOG_MIN;
        }
    }
    if (alarms_out) {
        *alarms_out = alarms;
    }
    return L;
}

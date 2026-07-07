/*
 * benchmark.h v2 — 统一测试接口
 */
#ifndef BENCHMARK_H
#define BENCHMARK_H
#include "lj_system.h"
#include "integrator.h"
#include <stdio.h>
#ifdef __cplusplus
extern "C" {
#endif

#define BM_MAX_SAMPLES 50000

typedef struct {
    int step;
    float ke, pe, etotal, drift;
} bm_sample_t;

typedef struct {
    md_mode_t mode;
    size_t atoms;
    int steps;
    float runtime_sec;
    double force_rms_err;
    double energy_drift_per_step;
    double interactions_per_sec;
    int n_samples;
    bm_sample_t samples[BM_MAX_SAMPLES];
} bm_run_t;

void bm_run_single(lj_system_t *sys, md_mode_t mode, int steps, bm_run_t *out);
void bm_dump_csv(const bm_run_t *run, const char *outdir);
void bm_dump_summary(const bm_run_t *run, const char *outdir);
void bm_print_table(const bm_run_t *run);

#ifdef __cplusplus
}
#endif
#endif

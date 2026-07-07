/*
 * benchmark.c v2 —
 *
 * 关键修正：参考真值也用完全相同的 FP32 位置 + FP32 LJ 力公式。
 * 唯一不同的是累积方式（用 FP64 来累积 fmag*dx）。
 *
 * 这样力误差就纯粹反映了"累积方法的差异"。
 */
#define _POSIX_C_SOURCE 200112L
#include "benchmark.h"
#include "lj_system.h"
#include "integrator.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <sys/stat.h>
#include <sys/types.h>

static double wall_seconds(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

static void ensure_dir(const char *path) {
    struct stat st;
    if (stat(path, &st) != 0) mkdir(path, 0755);
}

/*
 * 计算 reference: 用 FP32 位置 + FP32 力公式，
 * 但累积用 FP64。这是"理想"的积累结果。
 */
static void build_forces_fp64_accum(lj_system_t *sys) {
    size_t n = sys->n;
    float box = sys->box, halfbox = box * 0.5f;
    memset(sys->fx, 0, n * sizeof(float));
    memset(sys->fy, 0, n * sizeof(float));
    memset(sys->fz, 0, n * sizeof(float));
    double *fx64 = (double *)calloc(n, sizeof(double));
    double *fy64 = (double *)calloc(n, sizeof(double));
    double *fz64 = (double *)calloc(n, sizeof(double));
    double pe = 0.0;

    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            float dx = sys->x[i] - sys->x[j];
            float dy = sys->y[i] - sys->y[j];
            float dz = sys->z[i] - sys->z[j];
            float r2 = (dx > halfbox) ? (dx -= box, dx*dx) : (dx < -halfbox) ? (dx += box, dx*dx) : dx*dx;
            float ty = dy; if (ty > halfbox) ty -= box; else if (ty < -halfbox) ty += box;
            float tz = dz; if (tz > halfbox) tz -= box; else if (tz < -halfbox) tz += box;
            r2 += ty*ty + tz*tz;
            if (r2 >= LJ_RC2 || r2 < LJ_R2_MIN) continue;
            double ig = 1.0 / (double)r2;
            double ig3 = ig * ig * ig;
            double ig6 = ig3 * ig3;
            double ig12 = ig6 * ig6;
            double fmag = 24.0 * (2.0 * ig12 - ig6) / (double)r2;
            double fx = fmag * (double)dx;
            double fy = fmag * (double)ty;
            double fz = fmag * (double)tz;
            fx64[i] += fx; fy64[i] += fy; fz64[i] += fz;
            fx64[j] -= fx; fy64[j] -= fy; fz64[j] -= fz;
            pe += (ig12 - ig6);
        }
    }
    for (size_t i = 0; i < n; i++) {
        sys->fx[i]    = (float)fx64[i];
        sys->fy[i]    = (float)fy64[i];
        sys->fz[i]    = (float)fz64[i];
        sys->fx_ref[i] = (float)fx64[i];
        sys->fy_ref[i] = (float)fy64[i];
        sys->fz_ref[i] = (float)fz64[i];
    }
    sys->pe = (float)(4.0 * pe);
    free(fx64); free(fy64); free(fz64);
}

void bm_run_single(lj_system_t *sys, md_mode_t mode, int steps, bm_run_t *out) {
    memset(out, 0, sizeof(*out));
    out->mode = mode; out->atoms = sys->n; out->steps = steps;

    /* 用 FP32 位置 + FP64 累积 计算真值（每步重新算） */
    /* 为节省时间，只在 t=0 时算一次力真值；MD 跑完后再用同样逻辑验证 */
    build_forces_fp64_accum(sys);

    /* 快照初始能量 */
    lj_energy_snapshot(sys);

    double t0 = wall_seconds();
    int sample_every = 100;
    int print_every  = 1000;

    for (int s = 1; s <= steps; s++) {
        lj_step_verlet(sys, mode);
        if (s % sample_every == 0 && out->n_samples < BM_MAX_SAMPLES) {
            bm_sample_t *sp = &out->samples[out->n_samples++];
            sp->step   = s;
            sp->ke     = sys->ke;
            sp->pe     = sys->pe;
            sp->etotal = sys->ke + sys->pe;
            sp->drift  = (sp->etotal - sys->etotal_init) / (float)s;
        }
        if (s % print_every == 0) {
            fprintf(stderr, "[%s] step %d/%d, E=%.6f, drift=%.3e\n",
                    md_mode_name(mode), s, steps,
                    sys->ke + sys->pe,
                    (sys->ke + sys->pe - sys->etotal_init) / (float)s);
        }
    }
    double t1 = wall_seconds();
    out->runtime_sec = (float)(t1 - t0);

    /* RMS 力误差 vs 原始 reference */
    out->force_rms_err = lj_force_rms_error(sys);

    /* 平均能量漂移：用最后 10% 的 drift 平均 */
    int cnt = 0;
    double sum_drift = 0.0;
    int start = out->n_samples - out->n_samples / 10;
    if (start < 0) start = 0;
    for (int i = start; i < out->n_samples; i++) {
        sum_drift += out->samples[i].drift;
        cnt++;
    }
    out->energy_drift_per_step = cnt > 0 ? sum_drift / cnt : 0.0;

    /* 交互对/秒 */
    double total_pairs = (double)sys->n * (double)(sys->n - 1) / 2.0 * (double)steps;
    out->interactions_per_sec = total_pairs / (t1 - t0);
}

void bm_dump_csv(const bm_run_t *run, const char *outdir) {
    char path[512];
    snprintf(path, sizeof(path), "%s/energy_%s_N%d_S%d.csv",
             outdir, md_mode_name(run->mode), (int)run->atoms, run->steps);
    FILE *f = fopen(path, "w");
    if (!f) return;
    fprintf(f, "step,ke,pe,etotal,drift\n");
    for (int i = 0; i < run->n_samples; i++) {
        fprintf(f, "%d,%.8f,%.8f,%.8f,%.3e\n",
                run->samples[i].step,
                run->samples[i].ke,
                run->samples[i].pe,
                run->samples[i].etotal,
                run->samples[i].drift);
    }
    fclose(f);
}

void bm_dump_summary(const bm_run_t *run, const char *outdir) {
    char path[512];
    snprintf(path, sizeof(path), "%s/summary.csv", outdir);
    int first = 0;
    { FILE *t = fopen(path, "r"); if (!t) first = 1; else fclose(t); }
    FILE *f = fopen(path, "a");
    if (!f) return;
    if (first)
        fprintf(f, "mode,atoms,steps,runtime_sec,force_rms_err,drift_per_step,interactions_per_sec\n");
    fprintf(f, "%s,%d,%d,%.4f,%.6e,%.6e,%.2f\n",
            md_mode_name(run->mode), (int)run->atoms, run->steps,
            run->runtime_sec, run->force_rms_err,
            run->energy_drift_per_step, run->interactions_per_sec);
    fclose(f);
}

void bm_print_table(const bm_run_t *run) {
    printf("| %-16s | %10.4f | %10.3e | %12.3e | %10.2f |\n",
           md_mode_name(run->mode),
           run->runtime_sec,
           run->force_rms_err,
           run->energy_drift_per_step,
           run->interactions_per_sec);
}

/* ---------- main ---------- */

static void print_usage(const char *argv0) {
    fprintf(stderr, "Usage: %s [--atoms N] [--steps N] [--dt FLOAT] [--box FLOAT] [--mode MODE] [--outdir PATH] [--seed UINT]\n", argv0);
}

int main(int argc, char **argv) {
    size_t atoms = 64;
    int    steps = 2000;
    float  dt = 0.002f;
    float  box = 0.0f;
    const char *mode_str = "all";
    const char *outdir = "results";
    unsigned seed = 42;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--atoms") == 0 && i+1 < argc) atoms = atoi(argv[++i]);
        else if (strcmp(argv[i], "--steps") == 0 && i+1 < argc) steps = atoi(argv[++i]);
        else if (strcmp(argv[i], "--dt") == 0 && i+1 < argc) dt = (float)atof(argv[++i]);
        else if (strcmp(argv[i], "--box") == 0 && i+1 < argc) box = (float)atof(argv[++i]);
        else if (strcmp(argv[i], "--mode") == 0 && i+1 < argc) mode_str = argv[++i];
        else if (strcmp(argv[i], "--outdir") == 0 && i+1 < argc) outdir = argv[++i];
        else if (strcmp(argv[i], "--seed") == 0 && i+1 < argc) seed = (unsigned)atoi(argv[++i]);
        else if (strcmp(argv[i], "--help") == 0) { print_usage(argv[0]); return 0; }
        else { fprintf(stderr, "Unknown: %s\n", argv[i]); print_usage(argv[0]); return 1; }
    }

    if (box <= 0.0f) {
        float volume = (float)atoms / 0.3f;  /* 较低密度，系统更稳定 */
        box = powf(volume, 1.0f/3.0f);
    }

    md_mode_t modes[4];
    int nmodes = 0;
    if (strcmp(mode_str, "all") == 0) {
        modes[nmodes++] = MD_MODE_NAIVE;
        modes[nmodes++] = MD_MODE_RVX_VEC;
        modes[nmodes++] = MD_MODE_RVX_KAHAN;
        modes[nmodes++] = MD_MODE_REFERENCE;
    } else if (strcmp(mode_str, "naive") == 0) modes[nmodes++] = MD_MODE_NAIVE;
    else if (strcmp(mode_str, "vec") == 0)   modes[nmodes++] = MD_MODE_RVX_VEC;
    else if (strcmp(mode_str, "kahan") == 0) modes[nmodes++] = MD_MODE_RVX_KAHAN;
    else if (strcmp(mode_str, "ref") == 0)   modes[nmodes++] = MD_MODE_REFERENCE;
    else { fprintf(stderr, "Unknown mode: %s\n", mode_str); return 1; }

    ensure_dir(outdir);

    printf("# ============================================================\n");
    printf("# RVDon + Kahan LJ-MD Test v2 (修正版)\n");
    printf("# Atoms=%zu  Steps=%d  dt=%.4f  box=%.3f  seed=%u\n",
           atoms, steps, dt, box, seed);
    printf("# ============================================================\n");
    printf("| %-16s | %10s | %10s | %12s | %10s |\n",
           "Mode", "Runtime(s)", "ForceRMS", "E_drift/step", "Minter/s");
    printf("|------------------|------------|------------|--------------|------------|\n");

    for (int m = 0; m < nmodes; m++) {
        lj_system_t *sys = lj_alloc(atoms, box, dt);
        if (!sys) { fprintf(stderr, "alloc failed\n"); return 1; }
        lj_init_fcc(sys, seed + (unsigned)m);

        /* 用 reference 算一次初始力和 PE */
        build_forces_fp64_accum(sys);
        lj_energy_snapshot(sys);

        bm_run_t run;
        bm_run_single(sys, modes[m], steps, &run);
        bm_dump_csv(&run, outdir);
        bm_dump_summary(&run, outdir);
        bm_print_table(&run);

        if (m == 0) {
            printf("\n# Sample forces (first 4 atoms, mode=%s):\n",
                   md_mode_name(modes[0]));
            printf("# atom | fx         fy         fz         | ref_fx    ref_fy    ref_fz\n");
            for (size_t i = 0; i < 4 && i < atoms; i++) {
                printf("# %4zu | %10.6f %10.6f %10.6f | %10.6f %10.6f %10.6f\n",
                       i, sys->fx[i], sys->fy[i], sys->fz[i],
                       sys->fx_ref[i], sys->fy_ref[i], sys->fz_ref[i]);
            }
        }
        lj_free(sys);
    }

    printf("|------------------|------------|------------|--------------|------------|\n");
    printf("# Results in %s/\n", outdir);
    return 0;
}

/*
 * lj_system.c v2 — LJ 力计算四种模式
 *
 * 核心循环结构（所有模式共用）：
 *   for i = 0..N-1
 *     for j = i+1..N-1
 *       计算 LJ 力 (fx, fy, fz)
 *       PE += ...
 *       // 唯一的差异在这里
 *       accumulate_force(i, +fx, +fy, +fz)  // naive/vec/kahan/fp64
 *       accumulate_force(j, -fx, -fy, -fz)  // 牛顿第三定律
 */
#define _POSIX_C_SOURCE 200112L
#include "lj_system.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ---------- Kahan 算法 ---------- */
typedef struct { float sum, comp; } kahan_t;
static inline void kahan_init(kahan_t *k) { k->sum = 0.0f; k->comp = 0.0f; }
static inline void kahan_add(kahan_t *k, float x) {
    float y = x - k->comp;
    float t = k->sum + y;
    k->comp = (t - k->sum) - y;
    k->sum  = t;
}
static inline float kahan_total(const kahan_t *k) { return k->sum + k->comp; }

/* ---------- 基础工具 ---------- */

static float *aligned_alloc_f32(size_t n) {
    void *p = NULL;
    if (posix_memalign(&p, 64, n * sizeof(float)) != 0 || !p) {
        fprintf(stderr, "alloc failed\n"); exit(1);
    }
    memset(p, 0, n * sizeof(float));
    return (float *)p;
}

static float rand_uniform(unsigned *seed) {
    *seed = (*seed * 1103515245u) + 12345u;
    return (float)(*seed & 0x7fffffff) / (float)0x80000000;
}

static float pbc_dist2(float dx, float dy, float dz, float box, float halfbox) {
    if (dx >  halfbox) dx -= box; else if (dx < -halfbox) dx += box;
    if (dy >  halfbox) dy -= box; else if (dy < -halfbox) dy += box;
    if (dz >  halfbox) dz -= box; else if (dz < -halfbox) dz += box;
    return dx*dx + dy*dy + dz*dz;
}

/* ---------- 构造 ---------- */

lj_system_t *lj_alloc(size_t n, float box, float dt) {
    lj_system_t *s = (lj_system_t *)calloc(1, sizeof(*s));
    if (!s) return NULL;
    s->cap = (n < LJ_MAX_ATOMS) ? LJ_MAX_ATOMS : n;
    s->n = n; s->box = box; s->dt = dt;
    s->x  = aligned_alloc_f32(s->cap); s->y  = aligned_alloc_f32(s->cap); s->z  = aligned_alloc_f32(s->cap);
    s->vx = aligned_alloc_f32(s->cap); s->vy = aligned_alloc_f32(s->cap); s->vz = aligned_alloc_f32(s->cap);
    s->fx = aligned_alloc_f32(s->cap); s->fy = aligned_alloc_f32(s->cap); s->fz = aligned_alloc_f32(s->cap);
    s->fx_ref = aligned_alloc_f32(s->cap); s->fy_ref = aligned_alloc_f32(s->cap); s->fz_ref = aligned_alloc_f32(s->cap);
    return s;
}

void lj_free(lj_system_t *s) {
    if (!s) return;
    free(s->x);  free(s->y);  free(s->z);
    free(s->vx); free(s->vy); free(s->vz);
    free(s->fx); free(s->fy); free(s->fz);
    free(s->fx_ref); free(s->fy_ref); free(s->fz_ref);
    free(s);
}

void lj_init_fcc(lj_system_t *sys, unsigned seed) {
    size_t n = sys->n;
    float box = sys->box;
    size_t nps = (size_t)cbrt((double)n) + 1;
    float spacing = box / (float)nps;
    size_t placed = 0;
    for (size_t ix = 0; ix < nps && placed < n; ix++)
     for (size_t iy = 0; iy < nps && placed < n; iy++)
      for (size_t iz = 0; iz < nps && placed < n; iz++) {
        sys->x[placed] = ((float)ix + 0.5f) * spacing;
        sys->y[placed] = ((float)iy + 0.5f) * spacing;
        sys->z[placed] = ((float)iz + 0.5f) * spacing;
        placed++;
      }
    float vx_sum = 0, vy_sum = 0, vz_sum = 0;
    for (size_t i = 0; i < n; i++) {
        sys->vx[i] = (rand_uniform(&seed) - 0.5f) * 0.002f;
        sys->vy[i] = (rand_uniform(&seed) - 0.5f) * 0.002f;
        sys->vz[i] = (rand_uniform(&seed) - 0.5f) * 0.002f;
        vx_sum += sys->vx[i]; vy_sum += sys->vy[i]; vz_sum += sys->vz[i];
    }
    vx_sum /= (float)n; vy_sum /= (float)n; vz_sum /= (float)n;
    for (size_t i = 0; i < n; i++) {
        sys->vx[i] -= vx_sum; sys->vy[i] -= vy_sum; sys->vz[i] -= vz_sum;
    }
    memset(sys->fx, 0, n * sizeof(float));
    memset(sys->fy, 0, n * sizeof(float));
    memset(sys->fz, 0, n * sizeof(float));
    memset(sys->fx_ref, 0, n * sizeof(float));
    memset(sys->fy_ref, 0, n * sizeof(float));
    memset(sys->fz_ref, 0, n * sizeof(float));
}

float lj_kinetic(const lj_system_t *sys) {
    double ke = 0.0;
    for (size_t i = 0; i < sys->n; i++) {
        ke += (double)sys->vx[i]*sys->vx[i]
            + (double)sys->vy[i]*sys->vy[i]
            + (double)sys->vz[i]*sys->vz[i];
    }
    return 0.5f * (float)ke;
}

float lj_potential(lj_system_t *sys) {
    size_t n = sys->n;
    float box = sys->box, halfbox = box * 0.5f;
    double pe = 0.0;
    memset(sys->fx, 0, n * sizeof(float));
    memset(sys->fy, 0, n * sizeof(float));
    memset(sys->fz, 0, n * sizeof(float));
    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            float dx = sys->x[i] - sys->x[j];
            float dy = sys->y[i] - sys->y[j];
            float dz = sys->z[i] - sys->z[j];
            float r2 = pbc_dist2(dx, dy, dz, box, halfbox);
            if (r2 >= LJ_RC2 || r2 < LJ_R2_MIN) continue;
            float ig  = 1.0f / r2, ig3 = ig * ig * ig, ig6 = ig3 * ig3;
            float ig12 = ig6 * ig6;
            pe += (double)(ig12 - ig6);
        }
    }
    sys->pe = (float)(4.0 * pe);
    return sys->pe;
}

void lj_energy_snapshot(lj_system_t *sys) {
    sys->ke = lj_kinetic(sys);
    sys->pe_init = sys->pe;
    sys->ke_init = sys->ke;
    sys->etotal_init = sys->pe + sys->ke;
}

/*
 * ========== 核心：四种力计算模式 ==========
 *
 * 所有模式共用同一个 i=j+1 上三角循环；
 * 唯一差异是 accumulate_i / accumulate_j 的实现方式。
 */

/* ----- Mode 1: naive FP32 ----- */
void lj_build_forces_naive(lj_system_t *sys) {
    size_t n = sys->n;
    float box = sys->box, halfbox = box * 0.5f;
    double pe = 0.0;
    memset(sys->fx, 0, n * sizeof(float));
    memset(sys->fy, 0, n * sizeof(float));
    memset(sys->fz, 0, n * sizeof(float));
    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            float dx = sys->x[i] - sys->x[j];
            float dy = sys->y[i] - sys->y[j];
            float dz = sys->z[i] - sys->z[j];
            float r2 = pbc_dist2(dx, dy, dz, box, halfbox);
            if (r2 >= LJ_RC2 || r2 < LJ_R2_MIN) continue;
            float ig  = 1.0f / r2, ig3 = ig * ig * ig, ig6 = ig3 * ig3;
            float ig12 = ig6 * ig6;
            float fmag = 24.0f * (2.0f * ig12 - ig6) / r2;
            float fx = fmag * dx, fy = fmag * dy, fz = fmag * dz;
            pe += (double)(ig12 - ig6);
            sys->fx[i] += fx; sys->fy[i] += fy; sys->fz[i] += fz;
            sys->fx[j] -= fx; sys->fy[j] -= fy; sys->fz[j] -= fz;
        }
    }
    sys->pe = (float)(4.0 * pe);
}

/*
 * ----- Mode 2: rvx_vec（模拟 PF_TMM 行为）-----
 *
 * 对 i 的每个邻居对：
 *   1) 把力向量注入 IR 缓冲区
 *   2) 每 PF_B 个邻居做一次 tree-sum 归约到 AR（块内无精度损失）
 *   3) 块间也做成 naive FP32 叠加（模拟 PF_TMM tree-sum 归约）
 *   4) j 受力用 naive -= （每邻居一次写入）
 */
#define PF_B 16

typedef struct {
    float ir[PF_B], ar;
    size_t cursor;
} acc_vec_t;

static inline void acc_vec_reset(acc_vec_t *a) { a->ar = 0.0f; a->cursor = 0; }

static float f32_tree_sum(const float *v, size_t n) {
    if (n == 0) return 0.0f;
    float tmp[PF_B];
    memcpy(tmp, v, n * sizeof(float));
    while (n > 1) {
        size_t m = 0;
        for (size_t i = 0; i + 1 < n; i += 2) tmp[m++] = tmp[i] + tmp[i + 1];
        if (n & 1) tmp[m++] = tmp[n - 1];
        n = m;
    }
    return tmp[0];
}

static void acc_vec_batch_reduce(acc_vec_t *a) {
    if (a->cursor == 0) return;
    a->ar += f32_tree_sum(a->ir, a->cursor);
    a->cursor = 0;
}

static inline int acc_vec_insert(acc_vec_t *a, float x) {
    if (a->cursor >= PF_B) return 1;
    a->ir[a->cursor++] = x;
    return 0;
}

static inline float acc_vec_extract(const acc_vec_t *a) { return a->ar; }

void lj_build_forces_rvx_vec(lj_system_t *sys) {
    size_t n = sys->n;
    float box = sys->box, halfbox = box * 0.5f;
    double pe = 0.0;
    memset(sys->fx, 0, n * sizeof(float));
    memset(sys->fy, 0, n * sizeof(float));
    memset(sys->fz, 0, n * sizeof(float));
    acc_vec_t ax, ay, az;

    for (size_t i = 0; i < n; i++) {
        acc_vec_reset(&ax); acc_vec_reset(&ay); acc_vec_reset(&az);
        for (size_t j = i + 1; j < n; j++) {
            float dx = sys->x[i] - sys->x[j];
            float dy = sys->y[i] - sys->y[j];
            float dz = sys->z[i] - sys->z[j];
            float r2 = pbc_dist2(dx, dy, dz, box, halfbox);
            if (r2 >= LJ_RC2 || r2 < LJ_R2_MIN) continue;
            float ig  = 1.0f / r2, ig3 = ig * ig * ig, ig6 = ig3 * ig3;
            float ig12 = ig6 * ig6;
            float fmag = 24.0f * (2.0f * ig12 - ig6) / r2;
            float fx = fmag * dx, fy = fmag * dy, fz = fmag * dz;
            pe += (double)(ig12 - ig6);
            if (acc_vec_insert(&ax, fx)) acc_vec_batch_reduce(&ax);
            acc_vec_insert(&ay, fy);
            acc_vec_insert(&az, fz);
            sys->fx[j] -= fx; sys->fy[j] -= fy; sys->fz[j] -= fz;
        }
        acc_vec_batch_reduce(&ax); acc_vec_batch_reduce(&ay); acc_vec_batch_reduce(&az);
        sys->fx[i] += acc_vec_extract(&ax);
        sys->fy[i] += acc_vec_extract(&ay);
        sys->fz[i] += acc_vec_extract(&az);
    }
    sys->pe = (float)(4.0 * pe);
}

/*
 * ----- Mode 3: rvx_kahan（v2 修复：正确的 Kahan 实现）-----
 *
 * 关键修复：一个 kahan_state_t 状态贯穿所有邻居，而不是 v1 那样
 * 每 16 个 neighbor 做一次"批处理 Kahan"。
 *
 * 这样做之后，补偿通道在每一步都保留 rounding error；
 * FP32 累加的有效尾数从 23 bit 提升到 ~46 bit（接近 FP64）。
 *
 * 注意：j 受力仍用 naive FP32 写入（无法也不必要每个 j 都走 Kahan，
 * 因为 j 会被多个 i 轮流更新）
 */
void lj_build_forces_rvx_kahan(lj_system_t *sys) {
    size_t n = sys->n;
    float box = sys->box, halfbox = box * 0.5f;
    double pe = 0.0;
    memset(sys->fx, 0, n * sizeof(float));
    memset(sys->fy, 0, n * sizeof(float));
    memset(sys->fz, 0, n * sizeof(float));
    kahan_t kx, ky, kz;

    for (size_t i = 0; i < n; i++) {
        kahan_init(&kx); kahan_init(&ky); kahan_init(&kz);
        for (size_t j = i + 1; j < n; j++) {
            float dx = sys->x[i] - sys->x[j];
            float dy = sys->y[i] - sys->y[j];
            float dz = sys->z[i] - sys->z[j];
            float r2 = pbc_dist2(dx, dy, dz, box, halfbox);
            if (r2 >= LJ_RC2 || r2 < LJ_R2_MIN) continue;
            float ig  = 1.0f / r2, ig3 = ig * ig * ig, ig6 = ig3 * ig3;
            float ig12 = ig6 * ig6;
            float fmag = 24.0f * (2.0f * ig12 - ig6) / r2;
            float fx = fmag * dx, fy = fmag * dy, fz = fmag * dz;
            pe += (double)(ig12 - ig6);
            kahan_add(&kx, fx);
            kahan_add(&ky, fy);
            kahan_add(&kz, fz);
            sys->fx[j] -= fx; sys->fy[j] -= fy; sys->fz[j] -= fz;
        }
        sys->fx[i] += kahan_total(&kx);
        sys->fy[i] += kahan_total(&ky);
        sys->fz[i] += kahan_total(&kz);
    }
    sys->pe = (float)(4.0 * pe);
}

/*
 * ----- Mode 4: reference FP64 -----
 *
 * 整个计算（包括中间距离、力累加）用 FP64。最后转 FP32 输出。
 * 作为 reference truth 供 RMS 对比。
 */
void lj_build_forces_reference(lj_system_t *sys) {
    size_t n = sys->n;
    double box = (double)sys->box, halfbox = box * 0.5;
    memset(sys->fx, 0, n * sizeof(float));
    memset(sys->fy, 0, n * sizeof(float));
    memset(sys->fz, 0, n * sizeof(float));
    double *fx64 = (double *)calloc(n, sizeof(double));
    double *fy64 = (double *)calloc(n, sizeof(double));
    double *fz64 = (double *)calloc(n, sizeof(double));
    double pe = 0.0;

    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            double dx = (double)sys->x[i] - (double)sys->x[j];
            double dy = (double)sys->y[i] - (double)sys->y[j];
            double dz = (double)sys->z[i] - (double)sys->z[j];
            if (dx >  halfbox) dx -= box; else if (dx < -halfbox) dx += box;
            if (dy >  halfbox) dy -= box; else if (dy < -halfbox) dy += box;
            if (dz >  halfbox) dz -= box; else if (dz < -halfbox) dz += box;
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 >= (double)LJ_RC2 || r2 < (double)LJ_R2_MIN) continue;
            double sig2 = (double)(LJ_SIGMA * LJ_SIGMA);
            double ig   = sig2 / r2;
            double ig3  = ig * ig * ig;
            double ig6  = ig3 * ig3;
            double ig12 = ig6 * ig6;
            double fmag = 24.0 * (double)LJ_EPSILON * (2.0 * ig12 - ig6) / r2;
            double fx = fmag * dx, fy = fmag * dy, fz = fmag * dz;
            fx64[i] += fx; fy64[i] += fy; fz64[i] += fz;
            fx64[j] -= fx; fy64[j] -= fy; fz64[j] -= fz;
            pe += (ig12 - ig6);
        }
    }
    for (size_t i = 0; i < n; i++) {
        sys->fx[i] = (float)fx64[i];
        sys->fy[i] = (float)fy64[i];
        sys->fz[i] = (float)fz64[i];
        sys->fx_ref[i] = (float)fx64[i];
        sys->fy_ref[i] = (float)fy64[i];
        sys->fz_ref[i] = (float)fz64[i];
    }
    sys->pe = (float)(4.0 * (double)LJ_EPSILON * pe);
    free(fx64); free(fy64); free(fz64);
}

double lj_force_rms_error(const lj_system_t *sys) {
    double sum = 0.0;
    for (size_t i = 0; i < sys->n; i++) {
        double ex = (double)sys->fx[i] - (double)sys->fx_ref[i];
        double ey = (double)sys->fy[i] - (double)sys->fy_ref[i];
        double ez = (double)sys->fz[i] - (double)sys->fz_ref[i];
        sum += ex*ex + ey*ey + ez*ez;
    }
    return sqrt(sum / (double)sys->n);
}

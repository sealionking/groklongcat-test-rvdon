/*
 * lj_system.h v2 — Lennard-Jones 粒子系统
 *
 * v2 修复：把 Kahan 正确地实现为"单原子 Kahan 状态贯穿所有邻居"，
 * 而不是 v1 错误的"批处理 Kahan"。
 *
 * 四种力模式使用完全相同的 i=j+1 上三角 + 牛顿第三定律循环：
 *   - naive_fp32:    sys->fx[i] += fmag * dx
 *   - rvx_vec:       每邻居写入 IR 缓冲区，每 PF_B 个归约到 AR，
 *                     块内用 tree sum，块间用 Kahan 注入
 *   - rvx_kahan:     一个 kahan_state_t 贯穿所有邻居（正确实现）
 *   - reference_fp64: FP64 累加 reference truth
 */
#ifndef LJ_SYSTEM_H
#define LJ_SYSTEM_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

#define LJ_MAX_ATOMS 2048
#define LJ_SIGMA     1.0f
#define LJ_EPSILON   1.0f
#define LJ_MASS      1.0f
#define LJ_RC        2.5f
#define LJ_RC2       (LJ_RC * LJ_RC)
#define LJ_R2_MIN    (0.15f * 0.15f)

typedef struct {
    size_t n, cap;
    float *x, *y, *z;
    float *vx, *vy, *vz;
    float *fx, *fy, *fz;
    float *fx_ref, *fy_ref, *fz_ref;
    float box, dt;
    float pe, ke;
    float pe_init, ke_init, etotal_init;
} lj_system_t;

lj_system_t *lj_alloc(size_t n, float box, float dt);
void         lj_free (lj_system_t *sys);
void         lj_init_fcc(lj_system_t *sys, unsigned seed);

float lj_kinetic  (const lj_system_t *sys); /* FP64 累加 */
float lj_potential(lj_system_t *sys);       /* 会清 fx/fy/fz，只算 PE */
void  lj_energy_snapshot(lj_system_t *sys);

/* 四种力模式 */
void lj_build_forces_naive      (lj_system_t *sys);
void lj_build_forces_rvx_vec    (lj_system_t *sys); /* tree-sum 模拟 PF_TMM */
void lj_build_forces_rvx_kahan  (lj_system_t *sys); /* 正确的 Kahan */
void lj_build_forces_reference  (lj_system_t *sys); /* FP64 参考真值 */

double lj_force_rms_error(const lj_system_t *sys); /* vs fp_ref */

#ifdef __cplusplus
}
#endif
#endif

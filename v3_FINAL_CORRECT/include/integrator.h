/*
 * integrator.h v2 — Velocity Verlet 积分器
 */
#ifndef INTEGRATOR_H
#define INTEGRATOR_H
#include "lj_system.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    MD_MODE_NAIVE = 0,
    MD_MODE_RVX_VEC = 1,
    MD_MODE_RVX_KAHAN = 2,
    MD_MODE_REFERENCE = 3,
    MD_MODE_COUNT
} md_mode_t;

const char *md_mode_name(md_mode_t m);

/*
 * lj_step_verlet — 一步 Verlet：
 *   1) v += 0.5*dt*f/m
 *   2) r += dt*v
 *   3) 力重建 mode
 *   4) v += 0.5*dt*f/m
 *
 * 注意：apply_pbc 使用 while 而不是 if，防止原子跑出盒子
 */
void lj_step_verlet(lj_system_t *sys, md_mode_t mode);

#ifdef __cplusplus
}
#endif
#endif

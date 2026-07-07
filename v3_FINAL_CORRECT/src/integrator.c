#define _POSIX_C_SOURCE 200112L
#include "integrator.h"
#include "lj_system.h"
#include <string.h>
#include <math.h>

const char *md_mode_name(md_mode_t m) {
    switch (m) {
    case MD_MODE_NAIVE:     return "naive_fp32";
    case MD_MODE_RVX_VEC:   return "rvx_vec";
    case MD_MODE_RVX_KAHAN: return "rvx_kahan";
    case MD_MODE_REFERENCE: return "reference_fp64";
    default:                return "unknown";
    }
}

static float wrap_one(float x, float box) {
    /* 把 x 折回 [0, box) */
    x = fmodf(x, box);
    if (x < 0.0f) x += box;
    if (x >= box) x = 0.0f;
    return x;
}

static void apply_pbc(float *x, float *y, float *z, size_t n, float box) {
    for (size_t i = 0; i < n; i++) {
        x[i] = wrap_one(x[i], box);
        y[i] = wrap_one(y[i], box);
        z[i] = wrap_one(z[i], box);
    }
}

void lj_step_verlet(lj_system_t *sys, md_mode_t mode) {
    size_t n = sys->n;
    float dt = sys->dt;
    float hdt = 0.5f * dt;

    /* 半步步长 1 */
    for (size_t i = 0; i < n; i++) {
        sys->vx[i] += hdt * sys->fx[i];
        sys->vy[i] += hdt * sys->fy[i];
        sys->vz[i] += hdt * sys->fz[i];
    }

    /* 位置 */
    for (size_t i = 0; i < n; i++) {
        sys->x[i] += dt * sys->vx[i];
        sys->y[i] += dt * sys->vy[i];
        sys->z[i] += dt * sys->vz[i];
    }
    apply_pbc(sys->x, sys->y, sys->z, n, sys->box);

    /* 力重建 */
    switch (mode) {
    case MD_MODE_NAIVE:     lj_build_forces_naive(sys); break;
    case MD_MODE_RVX_VEC:   lj_build_forces_rvx_vec(sys); break;
    case MD_MODE_RVX_KAHAN: lj_build_forces_rvx_kahan(sys); break;
    case MD_MODE_REFERENCE: lj_build_forces_reference(sys); break;
    default: break;
    }

    /* 半步步长 2 */
    for (size_t i = 0; i < n; i++) {
        sys->vx[i] += hdt * sys->fx[i];
        sys->vy[i] += hdt * sys->fy[i];
        sys->vz[i] += hdt * sys->fz[i];
    }

    /* KE */
    sys->ke = lj_kinetic(sys);
    /* PE 已由对应的 build_forces_* 更新 */
}

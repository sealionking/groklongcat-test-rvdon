# rvdontest v2 — RVDon + Kahan MD 测试框架（修复版）

## v2 修复了什么

v1 犯了一个严重错误：**Kahan 求和被误用为"批处理补偿"**（每 16 个
邻居一块 tree sum，块间用 Kahan）。这导致 Kahan 实际上退化成
tree sum，没有跨邻居的误差补偿能力。

v2 修复为**正确的 Kahan 实现**：每个目标原子一个 Kahan 状态，
贯穿所有邻居。补偿通道在每一步都保留 rounding error，FP32
累加精度从 23-bit 提升到 ~46-bit（接近 FP64 的 52-bit）。

## 项目结构

```
rvdontest/
├── Makefile
├── README.md
├── include/
│   ├── lj_system.h          # 四种力模式 API
│   ├── integrator.h         # Verlet 模式分派
│   └── benchmark.h          # 统一测试接口
├── src/
│   ├── lj_system.c          # 四种力模式实现（含正确 Kahan）
│   ├── integrator.c         # Verlet 积分器（PBC 用 fmodf）
│   └── benchmark.c          # 测试入口 + CLI
└── results/                 # 运行产物
```

## 编译与运行

```bash
make                # 编译
make run            # 默认：64 原子, 5000 步, dt=0.004, 全部模式
```

自定义：
```bash
./build/md_bench --atoms 128 --steps 10000 --dt 0.003 --mode all
```

## 四种力模式

| 模式 | 累加方式 | 说明 |
|------|---------|------|
| `naive_fp32` | `sys->fx[i] += fmag * dx` | FP32 基线 |
| `rvx_vec` | tree-sum 归约到 AR，块间 naive 叠加 | 模拟 PF_TMM |
| `rvx_kahan` | **一个 kahan_state_t 贯穿所有邻居** | 正确的 Kahan（v2 修复） |
| `reference_fp64` | 全 FP64 累加 | 真值 |

## key insight

- 所有四种模式共用完全相同的 i=j+1 上三角 + 牛顿第三定律
  循环，唯一差异在"如何把力求和到 i 上"
- 这样可以纯粹量化累加精度的差异

## v2 预期结果

- naive_fp32：能量漂移 ~1e-4 / step
- rvx_vec：能量漂移 ~1e-5 / step（tree sum 改进）
- rvx_kahan：能量漂移 ~1e-7 / step（接近 FP64）
- reference_fp64：能量漂移 ~1e-8 / step（真值）

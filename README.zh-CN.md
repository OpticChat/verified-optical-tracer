# `verified-optical-tracer`

[English](README.md) | 简体中文 · **官网深度解读：** [中文长文](https://optic.chat/blog/verified-optical-tracer.html) / [English Write-Up](https://optic.chat/en/blog/verified-optical-tracer.html)

[![CI](https://github.com/OpticChat/verified-optical-tracer/actions/workflows/ci.yml/badge.svg)](https://github.com/OpticChat/verified-optical-tracer/actions/workflows/ci.yml)
[![Lean 4](https://img.shields.io/badge/Lean%204-0%20sorry-2ea44f?style=flat-square)](lean/VerifiedOptics/MediumState.lean)
[![Proptest](https://img.shields.io/badge/proptest-9%20properties%20%C3%97%2010k-blue?style=flat-square)](rust/tests/property_tests.rs)
[![License](https://img.shields.io/badge/License-MIT%20%2F%20Apache--2.0-lightgrey?style=flat-square)](#开源协议)

> **在工业级物理仿真中实测爆火的 AI 开发验证规则：** 非序列光学追迹的 FP64 CPU 参考内核（真值标尺），结合三角网格装配体、Lean 4 介质栈不变量证明与属性测试。
>
> *论证路径的最小样例：固定 ε → ULP 偏移 → 用形式化证明 + 属性测试锁定 CPU 真值标尺（本仓库）→ 在标尺约束下推进 GPU / FP32 加速优化。不是生产级追迹器。*

![三介质共面拼接：验证内核 vs 固定 ε 基线](artifacts/three_failure_cases_zh.png)

---

## 缘起：在工业物理上实测爆火的 AI 开发规则

本仓库是对前 Meta React 核心工程师 Lauren Tan（[`@poteto`](https://x.com/poteto) / 土豆姐）近期刷屏的 AI Coding Agent 开发规则的一次工业级实测——核心聚焦其中两条“带点妄想（delusional prompt）”的验证法则：
- *"find all implicit invariants, formally prove them or find counterexamples"*（找出所有隐含不变量，要么形式化证明，要么逼出反例）
- *"turn every bug we've ever fixed into a property test"*（把修过的每个 Bug 与边界都变成属性测试）

评论区最大的质疑是：**“这套打法写写 Web 或普通业务代码还行，真放到对精度吹毛求疵的工业物理仿真里，能落地吗？”** 我们挑了工业光学里极其隐蔽的静默故障——**非序列多介质 STL 光线追迹的尖角漏光与漏判全内反射（TIR）**，把整条 AI 辅助验证闭环从头到尾跑通：

| AI 验证规则 | 本仓库的落地方式 | 可复现证据 |
| :--- | :--- | :--- |
| **把隐含不变量形式化证明** | Lean 4 验证优先级介质栈（`MediumStack`）记账逻辑 | [`MediumState.lean`](lean/VerifiedOptics/MediumState.lean) — 16 条定理与引理，**0 `sorry`**，仅依赖标准公理 |
| **把每个 Bug 与边界变成属性测试** | Rust 9 套 `proptest` + 几何中点真值裁判（Geometric Oracle） | [`property_tests.rs`](rust/tests/property_tests.rs) — **CI 默认 9 万例**（本地加压 **90 万次**全绿），反例种子锁进 [`property_tests.proptest-regressions`](rust/tests/property_tests.proptest-regressions) |
| **靠反例驱动 AI Agent 自我纠错** | 初版代码自带 25% 共面栈错 + 2 个浮点边界暗坑；验证闭环当场全部抓出 | 详见 [§3. 检查手段抓到的真实 Bug](#3-检查手段抓到的真实-bug) |

**AI 工程方法论的核心启示**：AI 编程在工业物理里的威力，并不在于“一次就能写出零 Bug 的代码”——实际上初版确实踩了坑。真正的威力，在于给 AI 配上**绝不撒谎的机械真值裁判**（Lean 4 内核 + 几何中点属性测试 + 20 万条光线密集审计），让每一个隐蔽缺陷都被逼成可复现反例、逐一修净，并永久锁进 CI 回归。

---

## 这是什么

固定 `ε` 推进光线起点、只用一个状态变量记录折射率的传统追迹器，会在两种地方静默翻车：比 `ε` 更薄的介质层，以及多种介质共面交汇的锐角尖端。本仓库是一个规避这两类问题的精简参考内核，更重要的是配了一套**很难自欺的验证体系**：

1. **Lean 4 形式化证明**（[`MediumState.lean`](lean/VerifiedOptics/MediumState.lean)，0 `sorry`，仅依赖标准公理）：证明优先级介质栈的核心不变量——成对进出复原、互异优先级下进入顺序无关（`insert_comm`）、重叠体积非 LIFO 出射复原（`overlapping_exit_order_invariance`）、任意有限边界事件序列保持有序（`run_preserves_sorted`）、栈顶恒为最高优先级有效介质（`sorted_top_is_max`）。
2. **Rust FP64 参考内核**（[`rust/src/`](rust/src)）：Woop et al. 2013 水密求交、FP64 ULP 起点偏移（Wächter & Binder 2019）、优先级介质栈（Schmidt & Budge 2002），以及**共位面合并**：落在命中点 FP64 分辨率窗口内的所有三角面（胶合体共享面、三介质棱边、顶点）合并为单次事件处理，并结合局部角点几何裁定出射后的介质归属。
3. **9 套属性测试 × 10,000 例**（[`property_tests.rs`](rust/tests/property_tests.rs)）：内含**几何中点真值裁判**——强制要求每条光线每一段传播路径上，求解器当前持有的折射率必须与该段中点的独立空间几何归属判定完全一致。

> [!IMPORTANT]
> **验证边界说明**：Lean 4 证明覆盖的是**介质栈的组合与状态机逻辑**，不包含浮点几何求交与 Fresnel 物理计算；后两者由 9 套高压属性测试覆盖。Woop 2013、ULP 偏移与嵌套介质栈均为前人经典工作，本仓库的增量贡献在于端到端验证闭环与共位面处理机制。详见 [局限说明](#局限说明)。

---

## 实测结果（全部可由下方命令一键复现）

### 1. 薄介质层 — [`comparison_chart`](artifacts/comparison_chart.svg)

轴对齐平板，`n = 1.52`，厚度从 `10 mm` 压到 `10 nm`，20,000 条光线。对照组使用完全相同的水密求交器并按真实交点计算光程（OPL），**唯一差异只有固定 `ε` 偏移**。

| 求解器 | 首次丢光厚度 | 10 nm 丢光率 | 无丢光区最大光程平均相对误差 |
| :--- | :---: | :---: | :---: |
| 基线 `ε = 1e-4 m` | 87 µm | 100 % | `7.3e-12` |
| 基线 `ε = 1e-6 m` | 0.87 µm | 100 % | `7.3e-10` |
| 基线 `ε = 1e-8 m` | — | 0 % | `7.3e-8`（10 nm 处交点舍入） |
| **FP64 验证内核** | — | **0 %** | **`1.1e-16`** |

`1.1e-16` 为轴对齐平板实测值；任意三维旋转与 `±10 km` 刚体平移由 `prop_rigid_transform_opl_invariance` 验证至 `< 1e-11`。

### 2. 三介质共面拼接 — [`spliced_blocks_comparison_zh`](artifacts/spliced_blocks_comparison_zh.svg)、[`three_failure_cases_zh`](artifacts/three_failure_cases_zh.svg)

三个闭合 STL 实体**精确共享面**（无缩进、无重叠）：介质 1 `n = 1.52`、三角介质 3 `n = 1.25`（临界角 `53.1°`）、介质 2 `n = 1.85`（临界角 `32.7°`）。基线采用共形双侧网格 + 单变量折射率状态 + 沿光线方向固定 `ε` 偏移，**全程通用代码、无任何场景特判**（详见 [`common/splice.rs`](rust/examples/common/splice.rs)）。

| `ε`（20,001 条光线） | 跳过界面 | `ε` 穿出玻璃 | 误持折射率致漏判 TIR |
| :--- | :---: | :---: | :---: |
| `1e-4 m`（100 µm） | 26.20 % | 7.90 % | 2.33 % |
| `1e-5 m`（10 µm） | 2.51 % | 0.70 % | 0.21 % |
| `1e-6 m`（1 µm） | 0.24 % | 0.06 % | 0.02 % |
| `1e-7 m`（100 nm） | 0.02 % | 0.005 % | 0 % |
| `1e-8 m`（10 nm） | 0 % | 0 % | 0 % |
| **FP64 验证内核** | **介质栈错误：0 / 200,001** | | |

- 未跳面的光线，基线与验证内核逐点重合至 **≤ 8.7e-19 m**——基线绝非稻草人，它只在沿光线方向的几何厚度小于 `ε` 时失效。
- 死区随 `ε` 缩小而缩小，但在锐角尖端处厚度趋近于零，**永远无法归零**。
- 顶部三行图由程序按条件自动挑出典型光线；第 ③ 行复现了经典静默故障：`ε` 跳过介质 3 出射面后程序仍误持 `n = 1.25`，撞壁时 `52.2° < 53.1°` 判定折射漏光，而真实介质（`n = 1.85`）本应发生全内反射。

![三介质共面拼接全景对比与 ε 扫描](artifacts/spliced_blocks_comparison_zh.png)

![防漏光非序列光追的 5 种技术路线对比](artifacts/industry_methods_table_zh.png)

### 3. 检查手段抓到的真实 Bug

| 发现来源 | 真实 Bug | 修复方案 |
| :--- | :--- | :--- |
| 20 万条光线密集审计 | 两实体共享面处只触发了单个 Enter/Exit → **25% 光线**介质栈错乱 | 收集所有共位面，按网格去重触发事件 |
| `prop_closed_mesh_edge_vertex_crossings` | 光线恰好从八面体顶点射入：ULP 偏移把起点推出了相邻面 | 与命中点接触的面全部纳入共位集，按局部角点裁定归属 |
| 同一属性测试 | 极小掠射角（`cos θ ≈ 0.002`）擦过棱边：交点误差按 `1/cos θ` 放大超出了容差窗口 | 共位分辨率按 `1/cos θ` 自适应放缩 |

所有反例随机种子均保存在 [`property_tests.proptest-regressions`](rust/tests/property_tests.proptest-regressions)，每次 `cargo test` 自动重放。

---

## 代码架构

```text
lean/VerifiedOptics/MediumState.lean   Lean 4.36, 0 sorry: 介质栈不变量（insert/remove/step/run）
            │  同构算法（通过基于模型的属性测试逐步对齐，非代码提取）
            ▼
rust/src/
  math.rs        FP64 Vec3、offset_ray_fp64（256 ULP；|p|<1 处 2^-44 m）、offset_bound_fp64
  watertight.rs  Woop 2013 水密求交、点到三角形距离、共位命中收集
  medium.rs      优先级 MediumStack、Snell / Fresnel / TIR
  tracer.rs      非序列循环：共位面合并 → 事件生成 → 局部角点核对 → 光程累加
rust/tests/property_tests.rs           9 套属性测试 × 10,000 例
rust/examples/                         基准测试与全部图表生成脚本（共享几何见 common/splice.rs）
```

完整数学与算法说明见 [`ARCHITECTURE_AND_VERIFICATION.md`](ARCHITECTURE_AND_VERIFICATION.md)。

---

## 快速复现

```bash
# Lean 4 形式化验证（通过 elan 自动使用 lean/lean-toolchain 指定版本）
cd lean && lake build

# Rust 9 套属性测试（默认 90,000 例；压测可设 PROPTEST_CASES=100000 跑满 90 万例）
cd ../rust && cargo test --release

# 重新生成 artifacts/ 下的全部 CSV 与 SVG 图表
cargo run --release --example generate_benchmark
cargo run --release --example generate_splice_visual
cargo run --release --example generate_three_cases_visual
```

---

## 局限说明

- 采用暴力遍历求交（无 BVH）；网格由代码直接构造，**暂不含 STL 文件解析器**。
- 单条确定性路径（非全反射即透射），不含光线分裂或蒙特卡洛追迹。
- 间距小于 FP64 共位分辨率（原点附近约 `~1e-13 m`，随坐标量级与 `1/cos θ` 增大）的表面按共面处理；`|p| < 1` 区间内起点偏移为固定的 `2^-44 m`（已文档化的绝对容差，而非严格零）。
- 恰好落在棱边或顶点时法向不唯一：折射方向取主面法向，介质栈归属按局部角点几何核对；鞍形顶点回退至入射方向规则。
- 相同优先级时激活介质依赖进入顺序（Lean 的 `insert_comm` 要求互异优先级）。
- `T = 1 − R`（无损界面）是定义式，而非形式化验证得到的能量守恒结论。

## 开源协议

采用 [MIT](LICENSE) 或 [Apache-2.0](LICENSE-APACHE) 双许可协议，可任选其一使用。

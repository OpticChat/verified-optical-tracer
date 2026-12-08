# `verified-optical-tracer`

English | [简体中文](README.zh-CN.md) · **Blog:** [Engineering Write-Up (EN)](https://optic.chat/en/blog/verified-optical-tracer.html) / [中文深度长文](https://optic.chat/blog/verified-optical-tracer.html)

[![CI](https://github.com/OpticChat/verified-optical-tracer/actions/workflows/ci.yml/badge.svg)](https://github.com/OpticChat/verified-optical-tracer/actions/workflows/ci.yml)
[![Lean 4](https://img.shields.io/badge/Lean%204-0%20sorry-2ea44f?style=flat-square)](lean/VerifiedOptics/MediumState.lean)
[![Proptest](https://img.shields.io/badge/proptest-9%20properties%20%C3%97%2010k-blue?style=flat-square)](rust/tests/property_tests.rs)
[![License](https://img.shields.io/badge/License-MIT%20%2F%20Apache--2.0-lightgrey?style=flat-square)](#license)

> **Putting viral AI verification rules to work on industrial physics:** a small FP64 CPU reference ("golden oracle") for non-sequential optical ray tracing through triangle-mesh assemblies, with Lean 4-checked medium-stack invariants and property-based tests.
>
> *A minimal worked example of an approach — fixed ε → ULP offset → a CPU oracle locked by proofs + property tests (this repo) → GPU/FP32 work checked against it — not a production tracer.*

![3-Medium Cemented Splice: Verified Kernel vs Fixed-ε Baseline](artifacts/three_failure_cases_en.png)

---

## Motivation: Testing Viral AI Coding Rules on Industrial Physics

This repository is a live field test of Lauren Tan's ([`@poteto`](https://x.com/poteto)) viral AI coding agent rules — specifically the *"delusional prompt"* verification workflow:
- *"find all implicit invariants, formally prove them or find counterexamples"*
- *"turn every bug we've ever fixed into a property test"*

The most common skepticism in the replies was: *"Great for web apps, but does AI-assisted coding hold up on precision-critical industrial physics?"* We picked a notoriously silent failure mode in industrial optics — **sharp-corner light leaks and missed Total Internal Reflection (TIR) in non-sequential multi-medium STL ray tracing** — and ran the full AI verification loop end-to-end:

| AI Verification Rule | How It Lands in This Repo | Evidence |
| :--- | :--- | :--- |
| **Formally prove implicit invariants** | Priority `MediumStack` bookkeeping in Lean 4 | [`MediumState.lean`](lean/VerifiedOptics/MediumState.lean) — 16 theorems/lemmas, **0 `sorry`**, standard axioms only |
| **Turn bugs & edge cases into property tests** | 9 `proptest` suites + geometric midpoint IOR oracle | [`property_tests.rs`](rust/tests/property_tests.rs) — **90k cases in CI** (stressed to **900k** locally), seeds locked in [`property_tests.proptest-regressions`](rust/tests/property_tests.proptest-regressions) |
| **AI agent self-correction via counterexamples** | First draft had a 25% shared-face stack bug + 2 float edge cases; proofs & property tests caught all 3 live | See [§3. Bugs the checks caught](#3-bugs-the-checks-caught) |

**The AI workflow takeaway:** the value isn't that an AI agent writes bug-free physics code on the first try — it didn't. The value is pairing the agent with **uncheatable mechanical oracles** (Lean 4's kernel + geometric midpoint property tests + dense 200k-ray audits) so every subtle flaw turns into a reproducible counterexample, gets fixed, and stays permanently locked in CI.

---

## What This Is

Ray tracers that advance the ray origin by a fixed `ε` and track the refractive index as a single state variable break in two places: layers thinner than `ε`, and sharp corners where several media meet. This repo is a compact reference kernel that avoids both, and — more importantly — a set of checks that make it hard to fool yourself:

1. **Lean 4** ([`MediumState.lean`](lean/VerifiedOptics/MediumState.lean), 0 `sorry`, standard axioms only): invariants of the priority-ordered medium stack — enter/exit restoration, insertion-order independence for distinct priorities (`insert_comm`), non-LIFO exit of overlapping volumes (`overlapping_exit_order_invariance`), sortedness preserved by every event sequence (`run_preserves_sorted`), top-of-stack is the max priority (`sorted_top_is_max`).
2. **Rust FP64 kernel** ([`rust/src/`](rust/src)): Woop et al. 2013 watertight intersection, FP64 ULP origin offset (Wächter & Binder 2019), priority medium stack (Schmidt & Budge 2002), and **co-located surface merging**: faces within the FP64 resolution of a hit point (cemented faces shared by two STL bodies, 3-medium edges, vertices) are processed as one event, with stack membership decided against the local corner geometry.
3. **9 property tests × 10,000 cases** ([`property_tests.rs`](rust/tests/property_tests.rs)), including a *geometric oracle*: on every traced segment, the active IOR must equal the IOR obtained by point classification of the segment midpoint.

> [!IMPORTANT]
> **Scope.** The Lean proofs cover the *combinatorics of the medium stack*, not floating-point geometry or Fresnel physics; those are covered by property tests. Woop 2013, ULP offsets, and priority stacks are prior work; the contribution here is the end-to-end verification loop and the co-located-surface handling. See [Limitations](#limitations).

---

## Results (All Reproducible Below)

### 1. Thin Layers — [`comparison_chart`](artifacts/comparison_chart.svg)

Axis-aligned slab, n = 1.52, 10 mm → 10 nm, 20,000 rays. The baseline uses the same intersector and measures OPL between true hit points; **only the fixed `ε` differs.**

| Solver | First lost ray at thickness | Loss at 10 nm | Max mean OPL rel. error (no-loss region) |
| :--- | :---: | :---: | :---: |
| Baseline `ε = 1e-4 m` | 87 µm | 100 % | 7.3e-12 |
| Baseline `ε = 1e-6 m` | 0.87 µm | 100 % | 7.3e-10 |
| Baseline `ε = 1e-8 m` | — | 0 % | 7.3e-8 (hit-point rounding at 10 nm) |
| **FP64 kernel** | — | **0 %** | **1.1e-16** |

The `1.1e-16` figure is for this axis-aligned case; rotated/translated slabs are checked to `< 1e-11` by `prop_rigid_transform_opl_invariance`.

### 2. 3-Medium Cemented Splice — [`spliced_blocks_comparison`](artifacts/spliced_blocks_comparison.svg), [`three_failure_cases`](artifacts/three_failure_cases_en.svg)

Three closed STL bodies that **share faces exactly** (no inset, no overlap): M1 n = 1.52, triangle M3 n = 1.25 (θc = 53.1°), M2 n = 1.85 (θc = 32.7°). Baseline = conformal two-sided mesh + IOR state + fixed `ε` along the ray, **generic code with no scene-specific branches**; its failures are detected only from the faces the `ε` jump steps over ([`common/splice.rs`](rust/examples/common/splice.rs)).

| `ε` (20,001 rays) | Skipped an interface | Punched out of glass | Missed a TIR (wrong IOR) |
| :--- | :---: | :---: | :---: |
| 1e-4 m | 26.20 % | 7.90 % | 2.33 % |
| 1e-5 m | 2.51 % | 0.70 % | 0.21 % |
| 1e-6 m | 0.24 % | 0.06 % | 0.02 % |
| 1e-7 m | 0.02 % | 0.005 % | 0 % |
| 1e-8 m | 0 % | 0 % | 0 % |
| **FP64 kernel** | **stack errors: 0 / 200,001** | | |

- Rays where the baseline skips nothing agree with the kernel to **≤ 8.7e-19 m** — the baseline is not a strawman; it fails only where geometry is thinner than `ε` along the ray.
- The dead zone shrinks with `ε` but never vanishes at a sharp vertex (the triangle's width goes to 0 at its apex).
- The three-row figure picks its rays automatically (closest to a reference angle satisfying each condition); row ③ reproduces the classic failure: `ε` skips M3's exit face, the tracer keeps n = 1.25, sees 52.2° < 53.1° and refracts where the true medium (n = 1.85) would totally reflect.

![3-Medium Cemented Splice Panorama & ε Sweep](artifacts/spliced_blocks_comparison.png)

![The Argument Path for Leak-Free STL Ray Tracing: 5 Approaches](artifacts/industry_methods_table_en.png)

### 3. Bugs the Checks Caught

| Found by | Bug | Fix |
| :--- | :--- | :--- |
| Dense 200k-ray sweep (audit) | Faces shared by two bodies: only one Enter/Exit applied → **25 % of rays** left with a corrupted stack | Gather all co-located surfaces, one event per mesh |
| `prop_closed_mesh_edge_vertex_crossings` | Ray entering an octahedron exactly at a vertex: the ULP offset pushed the origin out through the neighbouring face | Faces touching the hit point join the co-located set; membership decided from the local corner |
| Same property | Grazing hit (`cos θ ≈ 0.002`) next to an edge: hit-point error ∝ `1/cos θ` exceeded the resolution | Co-location resolution scales with `1/cos θ` |

Seeds are kept in [`property_tests.proptest-regressions`](rust/tests/property_tests.proptest-regressions) and re-run on every `cargo test`.

---

## Architecture

```text
lean/VerifiedOptics/MediumState.lean   Lean 4.36, 0 sorry: stack invariants (insert/remove/step/run)
            │  same algorithms (checked by model-based proptest, not code extraction)
            ▼
rust/src/
  math.rs        FP64 Vec3, offset_ray_fp64 (256 ULP; 2^-44 m below |p|=1), offset_bound_fp64
  watertight.rs  Woop 2013 intersection, point–triangle distance, co-located hit gathering
  medium.rs      priority MediumStack, Snell / Fresnel / TIR
  tracer.rs      non-sequential loop: co-located merge → events → local-corner reconcile → OPL
rust/tests/property_tests.rs           9 properties × 10,000 cases
rust/examples/                         benchmark + figures (shared geometry in common/splice.rs)
```

For full mathematical and algorithmic details, see [`ARCHITECTURE_AND_VERIFICATION.md`](ARCHITECTURE_AND_VERIFICATION.md).

---

## Quick Start

```bash
# Lean 4 (toolchain from lean/lean-toolchain via elan)
cd lean && lake build

# Rust: 9 property tests (90,000 cases); stress with PROPTEST_CASES=100000
cd ../rust && cargo test --release

# Regenerate every CSV / SVG in artifacts/
cargo run --release --example generate_benchmark
cargo run --release --example generate_splice_visual
cargo run --release --example generate_three_cases_visual
```

---

## Limitations

- Brute-force intersection (no BVH); meshes are built in code — **no STL file loader yet**.
- Single deterministic path (transmission unless TIR); no ray splitting / Monte Carlo.
- Surfaces closer than the FP64 co-location resolution (`~1e-13 m` near the origin, growing with coordinate magnitude and `1/cos θ`) are treated as coincident. Below `|p| = 1` the origin offset is a fixed `2^-44 m` — a documented tolerance, not zero.
- At an exact edge/vertex the surface normal is ambiguous; the refraction direction uses the primary face, and stack membership is reconciled with the local geometry. Saddle-shaped vertices fall back to the incoming-direction rule.
- Equal priorities make the active medium depend on entry order (Lean `insert_comm` requires distinct priorities).
- `T = 1 − R` (lossless interface) is a definition, not a verified energy-conservation result.

## License

Dual-licensed under [MIT](LICENSE) or [Apache-2.0](LICENSE-APACHE) at your option.

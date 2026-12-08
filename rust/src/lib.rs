//! Deterministic FP64 non-sequential optical ray tracing microkernel for triangle-mesh
//! assemblies, used as a CPU reference ("golden oracle") with Lean 4-checked medium-stack
//! lemmas and property-based tests.
//!
//! # What it does
//! - **IEEE-754 FP64 adaptive ULP ray origin offset** (`math::offset_ray_fp64`); below
//!   `|p| = 1` it falls back to a fixed `2^-44` m step (a documented, tiny tolerance).
//! - **Woop et al. (2013) watertight ray/triangle intersection** (`watertight`).
//! - **Priority-ordered `MediumStack`** whose insert/remove algorithms are the ones proved
//!   about in `lean/VerifiedOptics/MediumState.lean`, plus Snell/Fresnel/TIR (`medium`).
//! - **Non-sequential tracer** that gathers co-located surfaces (cemented faces, 3-medium
//!   edges) into one simultaneous event and accumulates optical path length (`tracer`).
//!
//! # Limitations
//! - Brute-force intersection (no BVH); meshes are built in code (no STL file loader yet).
//! - Follows a single deterministic path (transmission unless TIR), no ray splitting.
//! - Surfaces closer than the FP64 offset resolution (`math::offset_bound_fp64`, ~1e-13 m
//!   near the origin) are treated as coincident.

pub mod math;
pub mod medium;
pub mod tracer;
pub mod watertight;

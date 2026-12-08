# Architecture & Verification Notes

**Project:** `verified-optical-tracer` — FP64 CPU reference kernel for non-sequential optical ray tracing through triangle-mesh assemblies.

---

## 1. Failure modes addressed

1. **Fixed `ε` origin offset.** Advancing by a constant (`p + ε·d` or `p + ε·n`) skips any interface closer than `ε` along the ray (thin layers, the tip of an acute wedge) and, at large coordinates, can fall below rounding noise. Measured in `generate_benchmark` and `generate_splice_visual` with `ε` sweeps.
2. **IOR as a single state variable.** Once one interface is skipped, every later Snell/TIR decision uses the wrong `n` (e.g. a missed TIR at 52.2° because the tracer still believes n = 1.25 instead of 1.85).
3. **Coincident / co-located surfaces.** Cemented assemblies exported as separate STL bodies have faces that coincide exactly; 3-medium edges and vertices are touched by several meshes at once. Processing only the closest face loses the other bodies' Enter/Exit events. (The first version of this kernel had exactly this bug: 25 % of rays in a dense sweep ended with a corrupted stack.)

## 2. Lean 4 (`lean/VerifiedOptics/MediumState.lean`)

Model: `Medium {id, priority, ior}`, `MediumStack := List Medium` sorted by non-increasing priority, `step` = `insertMedium` / `removeMedium`, `run` = fold of `step`.

| Theorem | Statement (informal) |
| :--- | :--- |
| `enter_exit_invariance_arbitrary_priority` | fresh `id` ⇒ Enter m then Exit m restores the stack |
| `enter_exit_invariance` | special case with strictly highest priority |
| `insert_preserves_top_priority` | entering never lowers the top priority |
| `insert_preserves_sorted`, `remove_preserves_sorted`, `step_preserves_sorted`, `run_preserves_sorted` | sortedness is invariant under every finite event sequence |
| `sorted_top_is_max` | in a sorted stack the active medium has maximal priority |
| `insert_comm` | distinct priorities ⇒ the stack is independent of entry order |
| `overlapping_exit_order_invariance` | Enter a, Enter b, Exit a, Exit b (non-LIFO, overlapping volumes) restores the stack |

`#print axioms` shows only `propext`, `Quot.sound`, `Classical.choice`. **Not covered:** floating-point geometry, intersection, Snell/Fresnel. The Rust `MediumStack` implements the same algorithms and is compared step-by-step against a literal transcription of the Lean definitions (`prop_medium_stack_matches_reference_model`); there is no code extraction.

## 3. Rust kernel (`rust/src/`)

### 3.1 Origin offset (`math.rs`)
`offset_ray_fp64`: 256-ULP mantissa step per component for `|p_i| ≥ 1`; fixed `2^-44 ≈ 5.7e-14 m` below (a documented absolute tolerance). `offset_bound_fp64(p)` bounds the displacement and defines the kernel's **co-location resolution**.

### 3.2 Intersection (`watertight.rs`)
Woop, Benthin & Wald (JCGT 2013): per-vertex shear, antisymmetric edge functions, inclusive edge test, deterministic `(mesh_id, primitive_id)` tie-break. Plus `hits_up_to` (all hits within a `t` window) and `Triangle::distance_to` (Ericson §5.1.5).

### 3.3 Tracer loop (`tracer.rs`)
Per interaction:
1. Closest hit, skipping primitives co-located with the previous point.
2. **Co-located set** = ray hits within `w = 2·offset_bound·min(1/|cos θ|, 4096)` of the primary hit ∪ faces whose distance to the hit point is ≤ `w`.
3. Tentative events (one per mesh, from the incoming direction; mixed signs = graze = no event) give `n1`, `n2`; refract or TIR with the primary normal.
4. **Reconcile:** for each mesh in the co-located set, decide whether the *outgoing* direction enters it using the local corner (one face / convex corner: all half-spaces; concave corner: any; saddle: fall back to step 3). Apply the resulting Enter/Exit events.
5. Segment length = distance from the exact previous point to the primary hit plane; offset the origin; skip the co-located set on the next cast.

### 3.4 Interface physics (`medium.rs`)
Unpolarized Fresnel `R = (rs² + rp²)/2`, `T = 1 − R` by definition (lossless interface); TIR when `sin²θt > 1`.

## 4. Property tests (`rust/tests/property_tests.rs`, 10,000 cases each)

| # | Property | Oracle |
| :-: | :--- | :--- |
| 1 | `prop_thin_slab_no_skip` | 1e-8…1e2 m slabs: exactly 2 hits, vacuum after, OPL `< 1e-12` vs analytic |
| 2 | `prop_watertight_shared_edge_zero_leak` | rays at shared edges/vertices of fans always hit |
| 3 | `prop_nested_medium_stack_invariance` | 2–5 nested boxes: `2N` crossings, vacuum after |
| 4 | `prop_helmholtz_reciprocity` | geometric path reversibility: direction/origin `< 1e-10`, OPL `< 1e-11` |
| 5 | `prop_rigid_transform_opl_invariance` | rotation + `±10 km` translation: OPL `< 1e-11` |
| 6 | `prop_cemented_coincident_faces` | 2–4 slabs with exactly shared faces: one interaction per interface with 2 events, analytic OPL `< 1e-12` |
| 7 | `prop_spliced_assembly_stack_matches_geometry` | 3-medium splice: on every segment, active IOR = point classification of the midpoint |
| 8 | `prop_closed_mesh_edge_vertex_crossings` | rays aimed at octahedron vertices/edges/faces: stack non-empty ⇔ segment inside |
| 9 | `prop_medium_stack_matches_reference_model` | Rust stack = literal Lean model; Lean theorems hold on random event sequences |

Regression seeds live in `rust/tests/property_tests.proptest-regressions`.

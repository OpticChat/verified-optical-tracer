use proptest::prelude::*;
use verified_optical_tracer::math::Vec3;
use verified_optical_tracer::medium::{BoundaryEvent, Medium, MediumStack};
use verified_optical_tracer::tracer::{trace_ray, OpticalScene};
use verified_optical_tracer::watertight::{Triangle, WatertightRay};

#[path = "../examples/common/splice.rs"]
#[allow(dead_code)]
mod splice;

/// Literal transcription of Lean `insertMedium` (recursive, on a list).
fn ref_insert(m: Medium, s: &[Medium]) -> Vec<Medium> {
    match s.split_first() {
        None => vec![m],
        Some((x, xs)) => {
            if m.priority >= x.priority {
                let mut v = vec![m, *x];
                v.extend_from_slice(xs);
                v
            } else {
                let mut v = vec![*x];
                v.extend(ref_insert(m, xs));
                v
            }
        }
    }
}

/// Literal transcription of Lean `removeMedium`.
fn ref_remove(id: u32, s: &[Medium]) -> Vec<Medium> {
    match s.split_first() {
        None => vec![],
        Some((x, xs)) => {
            if x.id == id {
                xs.to_vec()
            } else {
                let mut v = vec![*x];
                v.extend(ref_remove(id, xs));
                v
            }
        }
    }
}

/// Closed, outward-oriented octahedron |x| + |y| + |z| = s.
fn octahedron(s: f64) -> Vec<(Vec3, Vec3, Vec3)> {
    let mut tris = Vec::new();
    for sx in [1.0, -1.0] {
        for sy in [1.0, -1.0] {
            for sz in [1.0, -1.0] {
                let a = Vec3::new(sx * s, 0.0, 0.0);
                let b = Vec3::new(0.0, sy * s, 0.0);
                let c = Vec3::new(0.0, 0.0, sz * s);
                if sx * sy * sz > 0.0 {
                    tris.push((a, b, c));
                } else {
                    tris.push((a, c, b));
                }
            }
        }
    }
    tris
}

/// Apply a 3x3 rotation matrix (constructed from Euler angles) to a vector.
fn rotate_vec(v: Vec3, rx: f64, ry: f64, rz: f64) -> Vec3 {
    let (sx, cx) = rx.sin_cos();
    let (sy, cy) = ry.sin_cos();
    let (sz, cz) = rz.sin_cos();

    // Rx
    let v1 = Vec3::new(v.x, cx * v.y - sx * v.z, sx * v.y + cx * v.z);
    // Ry
    let v2 = Vec3::new(cy * v1.x + sy * v1.z, v1.y, -sy * v1.x + cy * v1.z);
    // Rz
    Vec3::new(cz * v2.x - sz * v2.y, sz * v2.x + cz * v2.y, v2.z)
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(10_000))]

    /// Property 1: Thin slab from 1e-8 m to 100.0 m never skips an interface,
    /// hits strictly 2 surfaces, returns to vacuum, and matches analytic OPL to < 1e-12.
    #[test]
    fn prop_thin_slab_no_skip(
        log_thickness in -8.0f64..=2.0f64,
        ior in 1.1f64..=2.5f64,
        theta_deg in 0.0f64..=75.0f64,
        phi in 0.0f64..std::f64::consts::TAU,
    ) {
        let d = 10.0f64.powf(log_thickness);
        let theta = theta_deg.to_radians();
        let sin_t = theta.sin();
        let cos_t = theta.cos();
        let dir = Vec3::new(sin_t * phi.cos(), sin_t * phi.sin(), cos_t).normalize();

        // Make slab laterally wide enough that the refracted ray always exits through +Z
        let half_w = 200.0 * d.max(1.0);
        let mut scene = OpticalScene::new();
        scene.add_box(
            Medium::new(1, 10, ior),
            Vec3::new(-half_w, -half_w, 0.0),
            Vec3::new(half_w, half_w, d),
        );

        // Launch ray so it strikes near (0, 0, 0) on the -Z face
        let stand_off = d.max(1.0);
        let origin = -dir * stand_off;

        let res = trace_ray(&scene, origin, dir, MediumStack::new(), 16);

        prop_assert_eq!(
            res.steps.len(),
            2,
            "Expected strictly 2 hits for slab thickness d={:e} m, got {}",
            d,
            res.steps.len()
        );
        prop_assert!(
            res.final_stack.is_empty(),
            "MediumStack must return to vacuum after exiting slab"
        );

        // Analytic internal OPL = n * d / cos(theta_refracted)
        let sin_refr = sin_t / ior;
        let cos_refr = (1.0 - sin_refr * sin_refr).sqrt();
        let analytic_opl = ior * d / cos_refr;
        let rel_err = (res.internal_opl - analytic_opl).abs() / analytic_opl;

        prop_assert!(
            rel_err < 1e-12,
            "OPL relative error {:e} >= 1e-12 for d={:e}, ior={}, theta={}deg (got {:e}, expected {:e})",
            rel_err,
            d,
            ior,
            theta_deg,
            res.internal_opl,
            analytic_opl
        );
    }

    /// Property 2: Rays aimed directly at a shared edge midpoint or a shared vertex
    /// of coplanar or dihedral multi-triangle meshes always find a hit (no crack / leak).
    /// (Double *events* at shared edges are covered by Property 8.)
    #[test]
    fn prop_watertight_shared_edge_zero_leak(
        dihedral_deg in -35.0f64..=35.0f64,
        scale_log in -4.0f64..=3.0f64,
        theta_deg in 0.0f64..=45.0f64,
        phi in 0.0f64..std::f64::consts::TAU,
        aim_vertex in proptest::bool::ANY,
    ) {
        let s = 10.0f64.powf(scale_log);
        let z_wing = s * dihedral_deg.to_radians().tan();

        // 4-triangle fan meeting at shared central vertex (0, 0, 0) and sharing 4 interior edges
        let c  = Vec3::new(0.0, 0.0, 0.0);
        let p0 = Vec3::new( s,  0.0, z_wing);
        let p1 = Vec3::new(0.0,  s,  0.0);
        let p2 = Vec3::new(-s,  0.0, z_wing);
        let p3 = Vec3::new(0.0, -s,  0.0);

        let tris = [
            Triangle::new(c, p0, p1, 0, 0),
            Triangle::new(c, p1, p2, 0, 1),
            Triangle::new(c, p2, p3, 0, 2),
            Triangle::new(c, p3, p0, 0, 3),
        ];

        // Target either the shared central vertex or the midpoint of shared edge (c, p1)
        let target = if aim_vertex {
            c
        } else {
            (c + p1) * 0.5
        };

        let theta = theta_deg.to_radians();
        let dir = Vec3::new(
            theta.sin() * phi.cos(),
            theta.sin() * phi.sin(),
            theta.cos(),
        )
        .normalize();

        let origin = target - dir * (2.0 * s);
        let wt_ray = WatertightRay::new(origin, dir);
        let hit = wt_ray.intersect_mesh(&tris, None);

        prop_assert!(
            hit.is_some(),
            "Watertight ray leaked through shared {} at scale {:e}, dihedral={}deg",
            if aim_vertex { "vertex" } else { "edge" },
            s,
            dihedral_deg
        );
    }

    /// Property 3: Nested transparent boxes with distinct priorities strictly restore
    /// the MediumStack back to ambient vacuum after full traversal.
    #[test]
    fn prop_nested_medium_stack_invariance(
        num_layers in 2usize..=5usize,
        base_ior in 1.15f64..=1.6f64,
        ior_step in 0.05f64..=0.25f64,
        theta_deg in 0.0f64..=12.0f64,
        phi in 0.0f64..std::f64::consts::TAU,
    ) {
        let mut scene = OpticalScene::new();

        // Build concentric nested boxes: outer layers have lower priority, inner layers have higher priority
        for i in 0..num_layers {
            let half_xy = 50.0 - (i as f64) * 5.0;
            let z_half = (num_layers - i) as f64 * 0.5;
            let med = Medium::new(
                (i + 1) as u32,
                ((i + 1) * 10) as u32,
                base_ior + (i as f64) * ior_step,
            );
            scene.add_box(
                med,
                Vec3::new(-half_xy, -half_xy, -z_half),
                Vec3::new(half_xy, half_xy, z_half),
            );
        }

        let theta = theta_deg.to_radians();
        let dir = Vec3::new(
            theta.sin() * phi.cos(),
            theta.sin() * phi.sin(),
            theta.cos(),
        )
        .normalize();
        let z_launch = -(num_layers as f64) - 2.0;
        let origin = Vec3::new(0.0, 0.0, z_launch);

        let res = trace_ray(&scene, origin, dir, MediumStack::new(), 64);

        prop_assert_eq!(
            res.steps.len(),
            2 * num_layers,
            "Expected {} interface crossings for {} nested layers, got {}",
            2 * num_layers,
            num_layers,
            res.steps.len()
        );
        prop_assert!(
            res.final_stack.is_empty(),
            "MediumStack failed to return to vacuum: {:?}",
            res.final_stack
        );
    }

    /// Property 4: Helmholtz optical reciprocity — reversing a ray after passing through
    /// random multi-layer dielectric media returns it to the exact launch origin and direction.
    #[test]
    fn prop_helmholtz_reciprocity(
        d1 in 0.01f64..=2.0f64,
        d2 in 0.01f64..=2.0f64,
        gap in 0.01f64..=1.0f64,
        n1 in 1.15f64..=2.1f64,
        n2 in 1.15f64..=2.1f64,
        theta_deg in 0.0f64..=45.0f64,
        phi in 0.0f64..std::f64::consts::TAU,
    ) {
        let mut scene = OpticalScene::new();
        let half_w = 500.0;
        scene.add_box(
            Medium::new(1, 10, n1),
            Vec3::new(-half_w, -half_w, 0.0),
            Vec3::new(half_w, half_w, d1),
        );
        scene.add_box(
            Medium::new(2, 20, n2),
            Vec3::new(-half_w, -half_w, d1 + gap),
            Vec3::new(half_w, half_w, d1 + gap + d2),
        );

        let theta = theta_deg.to_radians();
        let dir_in = Vec3::new(
            theta.sin() * phi.cos(),
            theta.sin() * phi.sin(),
            theta.cos(),
        )
        .normalize();
        let origin_in = Vec3::new(0.0, 0.0, -1.0);

        let fwd = trace_ray(&scene, origin_in, dir_in, MediumStack::new(), 32);
        prop_assert_eq!(fwd.steps.len(), 4);
        prop_assert!(fwd.final_stack.is_empty());

        // Launch reversed ray from 1.0 m beyond the final exit point along -dir_out
        let rev_origin = fwd.final_point + fwd.final_dir * 1.0;
        let rev_dir = -fwd.final_dir;
        let rev = trace_ray(&scene, rev_origin, rev_dir, MediumStack::new(), 32);

        prop_assert_eq!(rev.steps.len(), 4);
        prop_assert!(rev.final_stack.is_empty());

        // 1. Reversed exit direction must equal -dir_in
        let dir_err = (rev.final_dir + dir_in).norm();
        prop_assert!(
            dir_err < 1e-10,
            "Helmholtz direction reciprocity error {:e} >= 1e-10",
            dir_err
        );

        // 2. Propagating back to the launch plane z = origin_in.z must recover origin_in
        let t_back = (origin_in.z - rev.final_point.z) / rev.final_dir.z;
        let recovered_origin = rev.final_point + rev.final_dir * t_back;
        let pos_err = (recovered_origin - origin_in).norm();
        prop_assert!(
            pos_err < 1e-10,
            "Helmholtz position reciprocity error {:e} >= 1e-10",
            pos_err
        );

        // 3. Forward and reverse internal OPL must match
        let opl_rel_err = (fwd.internal_opl - rev.internal_opl).abs() / fwd.internal_opl;
        prop_assert!(
            opl_rel_err < 1e-11,
            "Helmholtz OPL reciprocity error {:e} >= 1e-11",
            opl_rel_err
        );
    }

    /// Property 5: Rigid 3D rotation + large translation (±10,000 m) preserves optical path length
    /// to relative error < 1e-11.
    #[test]
    fn prop_rigid_transform_opl_invariance(
        thickness in 0.5f64..=5.0f64,
        ior in 1.2f64..=2.2f64,
        theta_deg in 0.0f64..=40.0f64,
        phi in 0.0f64..std::f64::consts::TAU,
        rx in 0.0f64..std::f64::consts::TAU,
        ry in 0.0f64..std::f64::consts::TAU,
        rz in 0.0f64..std::f64::consts::TAU,
        tx in -10_000.0f64..=10_000.0f64,
        ty in -10_000.0f64..=10_000.0f64,
        tz in -10_000.0f64..=10_000.0f64,
    ) {
        let half_w = 50.0;
        let mut scene_orig = OpticalScene::new();
        let med = Medium::new(1, 10, ior);
        scene_orig.add_box(
            med,
            Vec3::new(-half_w, -half_w, 0.0),
            Vec3::new(half_w, half_w, thickness),
        );

        let theta = theta_deg.to_radians();
        let dir_orig = Vec3::new(
            theta.sin() * phi.cos(),
            theta.sin() * phi.sin(),
            theta.cos(),
        )
        .normalize();
        let origin_orig = -dir_orig * 2.0;

        let res_orig = trace_ray(&scene_orig, origin_orig, dir_orig, MediumStack::new(), 16);
        prop_assert_eq!(res_orig.steps.len(), 2);

        // Apply rigid transform (R, T) to every vertex, ray origin, and ray direction
        let translation = Vec3::new(tx, ty, tz);
        let xform_pt = |p: Vec3| rotate_vec(p, rx, ry, rz) + translation;
        let xform_dir = |d: Vec3| rotate_vec(d, rx, ry, rz).normalize();

        let transformed_tris: Vec<(Vec3, Vec3, Vec3)> = scene_orig
            .triangles
            .iter()
            .map(|t| (xform_pt(t.v0), xform_pt(t.v1), xform_pt(t.v2)))
            .collect();

        let mut scene_xform = OpticalScene::new();
        scene_xform.add_mesh(med, &transformed_tris);

        let origin_xform = xform_pt(origin_orig);
        let dir_xform = xform_dir(dir_orig);

        let res_xform = trace_ray(&scene_xform, origin_xform, dir_xform, MediumStack::new(), 16);
        prop_assert_eq!(
            res_xform.steps.len(),
            res_orig.steps.len(),
            "Hit count changed under rigid transform"
        );

        let rel_err = (res_xform.internal_opl - res_orig.internal_opl).abs() / res_orig.internal_opl;
        prop_assert!(
            rel_err < 1e-11,
            "Rigid transform OPL relative error {:e} >= 1e-11 (orig={:e}, xform={:e})",
            rel_err,
            res_orig.internal_opl,
            res_xform.internal_opl
        );
    }

    /// Property 6: Cemented stack of 2–4 slabs whose interfaces are EXACTLY shared faces of
    /// different meshes (different lateral sizes, so the coincident faces are different
    /// triangles). Each interface must be one interaction with both events applied, the stack
    /// must return to vacuum, and OPL must match the analytic value.
    #[test]
    fn prop_cemented_coincident_faces(
        n_layers in 2usize..=4,
        log_d in proptest::collection::vec(-6.0f64..=0.0, 4),
        iors in proptest::collection::vec(1.2f64..=2.0, 4),
        prios in Just(vec![10u32, 20, 30, 40]).prop_shuffle(),
        theta_deg in 0.0f64..=35.0,
        phi in 0.0f64..std::f64::consts::TAU,
    ) {
        let mut scene = OpticalScene::new();
        let mut z = 0.0;
        let theta = theta_deg.to_radians();
        let mut analytic = 0.0;
        for k in 0..n_layers {
            let d = 10.0f64.powf(log_d[k]);
            let half_w = 60.0 + 9.0 * k as f64;
            scene.add_box(
                Medium::new(k as u32 + 1, prios[k], iors[k]),
                Vec3::new(-half_w, -half_w, z),
                Vec3::new(half_w, half_w, z + d),
            );
            z += d;
            let s = theta.sin() / iors[k];
            analytic += iors[k] * d / (1.0 - s * s).sqrt();
        }
        let dir = Vec3::new(theta.sin() * phi.cos(), theta.sin() * phi.sin(), theta.cos()).normalize();
        let res = trace_ray(&scene, -dir, dir, MediumStack::new(), 64);

        prop_assert_eq!(res.steps.len(), n_layers + 1, "one interaction per interface plane");
        for s in &res.steps[1..n_layers] {
            prop_assert_eq!(s.events.len(), 2, "cemented interface must apply Exit + Enter");
        }
        prop_assert!(res.final_stack.is_empty(), "stack not restored: {:?}", res.final_stack);
        let rel = (res.internal_opl - analytic).abs() / analytic;
        prop_assert!(rel < 1e-12, "OPL rel err {:e}", rel);
    }

    /// Property 7: 3-medium spliced assembly with exactly shared faces and sharp 3/4-medium
    /// corners. Oracle: on EVERY segment, the tracer's active IOR must equal the IOR found by
    /// geometric point classification at the segment midpoint; rays that leave the assembly
    /// must end with an empty stack.
    #[test]
    fn prop_spliced_assembly_stack_matches_geometry(
        sx in -1.0e-3f64..=-0.05e-3,
        sy in -0.3e-3f64..=0.3e-3,
        sz in -0.35e-3f64..=0.35e-3,
        deg in -60.0f64..=60.0,
        tilt in -10.0f64..=10.0,
    ) {
        let scene = splice::verified_scene();
        let (a, t) = (deg.to_radians(), tilt.to_radians());
        let dir = Vec3::new(a.cos() * t.cos(), t.sin(), a.sin() * t.cos());
        let origin = Vec3::new(sx, sy, sz);
        let max_b = 256;
        let res = trace_ray(&scene, origin, dir, MediumStack::new(), max_b);

        let mut prev = origin;
        for (i, s) in res.steps.iter().enumerate() {
            let mid = (prev + s.point) * 0.5;
            let truth = splice::true_ior_at(mid);
            prop_assert!(
                (truth - s.segment_ior).abs() < 1e-12,
                "segment {} uses n={} but geometry says n={} (mid={:?})", i, s.segment_ior, truth, mid
            );
            prev = s.point;
        }
        if res.steps.len() < max_b {
            prop_assert!(res.final_stack.is_empty(), "ray left with stack {:?}", res.final_stack);
        }
    }

    /// Property 8: Rays aimed exactly at vertices, edge midpoints and face centres of a closed
    /// octahedron (random direction, so many rays only graze a vertex/edge). The stack must be
    /// non-empty exactly on segments inside the solid, and empty at the end: no double events.
    #[test]
    fn prop_closed_mesh_edge_vertex_crossings(
        scale_log in -4.0f64..=2.0,
        kind in 0u8..3,
        which in 0usize..12,
        cos_t in -1.0f64..=1.0,
        phi in 0.0f64..std::f64::consts::TAU,
    ) {
        let s = 10.0f64.powf(scale_log);
        let mut scene = OpticalScene::new();
        scene.add_mesh(Medium::new(1, 10, 1.5), &octahedron(s));
        let axes = [
            Vec3::new(s, 0.0, 0.0), Vec3::new(-s, 0.0, 0.0),
            Vec3::new(0.0, s, 0.0), Vec3::new(0.0, -s, 0.0),
            Vec3::new(0.0, 0.0, s), Vec3::new(0.0, 0.0, -s),
        ];
        let target = match kind {
            0 => axes[which % 6],
            1 => {
                let edges = [(0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (1, 4), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5)];
                let (i, j) = edges[which];
                (axes[i] + axes[j]) * 0.5
            }
            _ => {
                let t = &scene.triangles[which % 8];
                (t.v0 + t.v1 + t.v2) * (1.0 / 3.0)
            }
        };
        let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
        let dir = Vec3::new(sin_t * phi.cos(), sin_t * phi.sin(), cos_t);
        let origin = target - dir * (3.0 * s);
        let max_b = 64;
        let res = trace_ray(&scene, origin, dir, MediumStack::new(), max_b);

        let mut prev = origin;
        for s_ in &res.steps {
            let mid = (prev + s_.point) * 0.5;
            let inside = mid.x.abs() + mid.y.abs() + mid.z.abs() < s * (1.0 - 1e-9);
            let stack_inside = s_.segment_ior != 1.0;
            prop_assert_eq!(inside, stack_inside, "segment inside={} but stack says {}", inside, stack_inside);
            prev = s_.point;
        }
        // (Several interactions are legitimate: the refracted ray may TIR inside the solid.)
        if res.steps.len() < max_b {
            prop_assert!(res.final_stack.is_empty(), "stack not restored: {:?}", res.final_stack);
        }
    }

    /// Property 9: Model-based test. The Rust `MediumStack` must agree step-by-step with a
    /// literal transcription of the Lean definitions on random event sequences (including
    /// equal priorities and exits of absent media), and the Lean theorems must hold on the
    /// resulting states: sortedness (`step_preserves_sorted`), top = max priority
    /// (`sorted_top_is_max`), and non-LIFO overlapping exit (`overlapping_exit_order_invariance`).
    #[test]
    fn prop_medium_stack_matches_reference_model(
        prios in proptest::collection::vec(0u32..6, 6),
        events in proptest::collection::vec((proptest::bool::ANY, 0usize..6), 0..40),
        a_idx in 0usize..6,
        b_idx in 0usize..6,
    ) {
        let media: Vec<Medium> = (0..6).map(|i| Medium::new(i as u32 + 1, prios[i], 1.0 + 0.1 * i as f64)).collect();
        let mut rust = MediumStack::new();
        let mut model: Vec<Medium> = Vec::new();
        for (enter, i) in events {
            let m = media[i];
            let e = if enter { BoundaryEvent::Enter(m) } else { BoundaryEvent::Exit(m) };
            rust.step(e);
            model = if enter { ref_insert(m, &model) } else { ref_remove(m.id, &model) };
            prop_assert_eq!(rust.entries(), &model[..]);
            prop_assert!(rust.entries().windows(2).all(|w| w[0].priority >= w[1].priority));
            prop_assert!(rust.entries().iter().all(|m| m.priority <= rust.top_priority()));
        }

        // Overlapping (non-LIFO) exit order on fresh media with distinct ids/priorities.
        let a = Medium::new(100, prios[a_idx] * 2, 1.4);
        let b = Medium::new(101, prios[b_idx] * 2 + 1, 1.6);
        let before = rust.clone();
        rust.step(BoundaryEvent::Enter(a));
        rust.step(BoundaryEvent::Enter(b));
        rust.step(BoundaryEvent::Exit(a));
        rust.step(BoundaryEvent::Exit(b));
        prop_assert_eq!(rust, before);
    }
}

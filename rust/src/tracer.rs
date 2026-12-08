//! Non-sequential optical ray tracing loop with co-located surface gathering,
//! adaptive FP64 ULP origin offsetting, and optical path length (OPL) accumulation.

use crate::math::{offset_bound_fp64, offset_ray_fp64, Vec3};
use crate::medium::{event_for, evaluate_interface_events, BoundaryEvent, Medium, MediumStack};
use crate::watertight::{Triangle, WatertightRay};

/// An optical STL mesh assembly carrying its assigned optical medium.
#[derive(Clone, Debug)]
pub struct OpticalScene {
    pub triangles: Vec<Triangle>,
    pub mesh_media: Vec<Medium>,
}

impl OpticalScene {
    pub fn new() -> Self {
        Self {
            triangles: Vec::new(),
            mesh_media: Vec::new(),
        }
    }

    /// Add a closed mesh of `(v0, v1, v2)` triangles associated with `medium`, returning its `mesh_id`.
    pub fn add_mesh(&mut self, medium: Medium, raw_triangles: &[(Vec3, Vec3, Vec3)]) -> u32 {
        let mesh_id = self.mesh_media.len() as u32;
        self.mesh_media.push(medium);
        for (prim_idx, &(v0, v1, v2)) in raw_triangles.iter().enumerate() {
            self.triangles
                .push(Triangle::new(v0, v1, v2, mesh_id, prim_idx as u32));
        }
        mesh_id
    }

    /// Convenience helper: build a closed, outward-oriented axis-aligned box `[min, max]` (12 triangles).
    pub fn add_box(&mut self, medium: Medium, min: Vec3, max: Vec3) -> u32 {
        let p000 = Vec3::new(min.x, min.y, min.z);
        let p100 = Vec3::new(max.x, min.y, min.z);
        let p010 = Vec3::new(min.x, max.y, min.z);
        let p110 = Vec3::new(max.x, max.y, min.z);
        let p001 = Vec3::new(min.x, min.y, max.z);
        let p101 = Vec3::new(max.x, min.y, max.z);
        let p011 = Vec3::new(min.x, max.y, max.z);
        let p111 = Vec3::new(max.x, max.y, max.z);

        // Outward-facing right-handed winding on all 6 faces
        let tris = [
            // -Z face (normal = (0, 0, -1))
            (p000, p010, p110),
            (p000, p110, p100),
            // +Z face (normal = (0, 0, +1))
            (p001, p101, p111),
            (p001, p111, p011),
            // -Y face (normal = (0, -1, 0))
            (p000, p100, p101),
            (p000, p101, p001),
            // +Y face (normal = (0, +1, 0))
            (p010, p011, p111),
            (p010, p111, p110),
            // -X face (normal = (-1, 0, 0))
            (p000, p001, p011),
            (p000, p011, p010),
            // +X face (normal = (+1, 0, 0))
            (p100, p110, p111),
            (p100, p111, p101),
        ];

        self.add_mesh(medium, &tris)
    }

    #[inline]
    pub fn medium_of(&self, mesh_id: u32) -> Medium {
        self.mesh_media
            .get(mesh_id as usize)
            .copied()
            .unwrap_or_else(Medium::vacuum)
    }
}

impl Default for OpticalScene {
    fn default() -> Self {
        Self::new()
    }
}

/// Record of a single surface interaction along a traced ray path.
#[derive(Clone, Debug)]
pub struct TraceStep {
    pub point: Vec3,
    pub normal: Vec3,
    pub dir_in: Vec3,
    pub dir_out: Vec3,
    /// Primary (closest, tie-broken) surface of this interaction.
    pub mesh_id: u32,
    pub primitive_id: u32,
    /// All primitives found co-located with the primary hit (includes the primary).
    pub colocated: Vec<(u32, u32)>,
    /// Boundary events applied by this interaction (at most one per mesh).
    pub events: Vec<BoundaryEvent>,
    pub segment_distance: f64,
    pub segment_ior: f64,
    pub reflectance: f64,
    pub transmittance: f64,
    pub is_tir: bool,
}

/// Full result of a deterministic non-sequential ray trace.
#[derive(Clone, Debug)]
pub struct TraceResult {
    /// Ordered list of surface interactions encountered by the ray.
    pub steps: Vec<TraceStep>,
    /// Total accumulated optical path length `鈭?(distance_i * ior_i)` between the
    /// initial launch origin and the final surface intersection.
    pub total_opl: f64,
    /// Accumulated OPL strictly inside non-vacuum media (between consecutive surface hits).
    pub internal_opl: f64,
    /// Final ray position (last hit point, or launch origin if 0 hits).
    pub final_point: Vec3,
    /// Final ray direction after the last interaction.
    pub final_dir: Vec3,
    /// Final medium stack state after the ray exits the scene (or hits `max_bounces`).
    pub final_stack: MediumStack,
    /// Cumulative transmitted power weight `鈭?T_i` (or `R_i` on TIR).
    pub power: f64,
}

/// Upper bound on `1 / |cos θ|` used to scale the co-location resolution at grazing
/// incidence (hit-point uncertainty along the surface grows like `1 / |cos θ|`).
const MAX_GRAZING_FACTOR: f64 = 4096.0;

/// Trace a single deterministic ray through `scene` (following transmission unless TIR occurs).
///
/// Per interaction:
/// 1. Find the closest watertight hit (Woop 2013), skipping the primitives that were
///    co-located with the previous interaction point.
/// 2. Gather every surface whose hit lies within the FP64 co-location resolution of the
///    primary hit (`offset_bound_fp64` along the normal, converted to ray distance).
///    These are cemented faces shared by several meshes, or shared edges/vertices.
/// 3. Resolve at most **one** event per mesh: all co-located faces of a mesh agree →
///    that `Enter`/`Exit`; they disagree → the ray only grazes that mesh (enter + exit at
///    one point), which by Lean `enter_exit_invariance_arbitrary_priority` leaves the
///    stack unchanged, so no event is applied.
/// 4. Apply all events at once (`n1` = top IOR before, `n2` = top IOR after), refract or
///    TIR with the primary normal, offset the origin by FP64 ULP stepping, and skip all
///    co-located primitives on the next cast.
///
/// Segment lengths are measured from the un-offset previous point to the primary hit plane.
pub fn trace_ray(
    scene: &OpticalScene,
    origin: Vec3,
    dir: Vec3,
    initial_stack: MediumStack,
    max_bounces: usize,
) -> TraceResult {
    let mut cast_origin = origin;
    let mut exact_point = origin;
    let mut current_dir = dir.normalize();
    let mut stack = initial_stack;
    let mut skip: Vec<(u32, u32)> = Vec::new();

    let mut steps = Vec::new();
    let mut total_opl = 0.0;
    let mut internal_opl = 0.0;
    let mut power = 1.0;

    for _ in 0..max_bounces {
        let wt_ray = WatertightRay::new(cast_origin, current_dir);
        let Some(hit) = wt_ray.intersect_mesh_excluding(&scene.triangles, &skip) else {
            break;
        };

        // --- Gather co-located surfaces -------------------------------------------------
        let cos_abs = current_dir.dot(hit.normal).abs();
        let grazing = (1.0 / cos_abs.max(1.0 / MAX_GRAZING_FACTOR)).min(MAX_GRAZING_FACTOR);
        let window = 2.0 * offset_bound_fp64(hit.point) * grazing;
        let group = wt_ray.hits_up_to(&scene.triangles, &skip, hit.t + window);
        // Every face passing within the FP64 resolution of the hit point is co-located with
        // it (shared edges/vertices the ray only touches, near-coincident faces): it is
        // skipped on the next cast and used to decide stack membership below.
        // Hit-point uncertainty grows like 1/|cos θ| at grazing incidence.
        let touch = window;
        let coloc_tris: Vec<&Triangle> = scene
            .triangles
            .iter()
            .filter(|t| !skip.contains(&t.id()))
            .filter(|t| {
                group.iter().any(|h| (h.mesh_id, h.primitive_id) == t.id())
                    || t.distance_to(hit.point) <= touch
            })
            .collect();
        let colocated: Vec<(u32, u32)> = coloc_tris.iter().map(|t| t.id()).collect();

        // --- One event per mesh ---------------------------------------------------------
        let mut events: Vec<BoundaryEvent> = Vec::new();
        let mut mesh_ids: Vec<u32> = group.iter().map(|h| h.mesh_id).collect();
        mesh_ids.sort_unstable();
        mesh_ids.dedup();
        for mid in mesh_ids {
            let medium = scene.medium_of(mid);
            let mut any_enter = false;
            let mut any_exit = false;
            for h in group.iter().filter(|h| h.mesh_id == mid) {
                match event_for(current_dir, h.normal, medium) {
                    BoundaryEvent::Enter(_) => any_enter = true,
                    BoundaryEvent::Exit(_) => any_exit = true,
                }
            }
            match (any_enter, any_exit) {
                (true, false) => events.push(BoundaryEvent::Enter(medium)),
                (false, true) => events.push(BoundaryEvent::Exit(medium)),
                _ => {} // tangential graze of this mesh: Enter then Exit = no change
            }
        }

        // --- Exact segment length & hit point on the primary plane ---------------------
        let segment_ior = stack.current_ior();
        let denom = current_dir.dot(hit.normal);
        let segment_distance = if denom != 0.0 {
            let t_plane = (hit.v0 - exact_point).dot(hit.normal) / denom;
            if t_plane.is_finite() && t_plane >= 0.0 {
                t_plane
            } else {
                hit.t
            }
        } else {
            hit.t
        };
        let raw_hit_point = exact_point + current_dir * segment_distance;
        // Snap orthogonally onto the primary triangle plane to remove 1-ULP normal drift
        let plane_drift = (raw_hit_point - hit.v0).dot(hit.normal);
        let exact_hit_point = raw_hit_point - hit.normal * plane_drift;
        total_opl += segment_distance * segment_ior;
        if !steps.is_empty() {
            internal_opl += segment_distance * segment_ior;
        }

        let interaction = evaluate_interface_events(current_dir, hit.normal, &events, &stack);

        // Lossless-interface bookkeeping: T is defined as 1 - R
        debug_assert!((interaction.reflectance + interaction.transmittance - 1.0).abs() <= 1e-15);

        let (next_dir, offset_normal) = match interaction.refracted_dir {
            Some(refr) => {
                power *= interaction.transmittance;
                (refr, interaction.transmit_offset_normal)
            }
            None => {
                // Total Internal Reflection
                power *= interaction.reflectance;
                (interaction.reflected_dir, interaction.reflect_offset_normal)
            }
        };

        // --- Reconcile the stack with the geometry the OUTGOING ray actually enters --------
        // For a single face this reproduces the usual rule (refracted ray: crossed; TIR: not
        // crossed). At an exact edge/vertex the normal is ambiguous, so membership of each
        // mesh is decided by testing `next_dir` against the local corner of that mesh.
        let mut applied: Vec<BoundaryEvent> = Vec::new();
        let mut group_meshes: Vec<u32> = coloc_tris.iter().map(|t| t.mesh_id).collect();
        group_meshes.sort_unstable();
        group_meshes.dedup();
        for mid in group_meshes {
            let medium = scene.medium_of(mid);
            let was_inside = stack.contains(medium.id);
            let mesh_hits: Vec<&Triangle> = coloc_tris.iter().copied().filter(|t| t.mesh_id == mid).collect();
            let tentative = interaction.events.iter().find(|e| match e {
                BoundaryEvent::Enter(m) | BoundaryEvent::Exit(m) => m.id == medium.id,
            });
            let fallback = match (tentative, interaction.refracted_dir.is_some()) {
                (Some(BoundaryEvent::Enter(_)), true) => true,
                (Some(BoundaryEvent::Exit(_)), true) => false,
                _ => was_inside,
            };
            let now_inside = local_inside(next_dir, &mesh_hits).unwrap_or(fallback);
            if now_inside && !was_inside {
                applied.push(BoundaryEvent::Enter(medium));
            } else if !now_inside && was_inside {
                applied.push(BoundaryEvent::Exit(medium));
            }
        }
        let next_stack = stack.stepped_all(&applied);

        steps.push(TraceStep {
            point: exact_hit_point,
            normal: hit.normal,
            dir_in: current_dir,
            dir_out: next_dir,
            mesh_id: hit.mesh_id,
            primitive_id: hit.primitive_id,
            colocated: colocated.clone(),
            events: applied,
            segment_distance,
            segment_ior,
            reflectance: interaction.reflectance,
            transmittance: interaction.transmittance,
            is_tir: interaction.is_tir,
        });

        exact_point = exact_hit_point;
        cast_origin = offset_ray_fp64(exact_hit_point, offset_normal);
        current_dir = next_dir;
        stack = next_stack;
        skip = colocated;
    }

    TraceResult {
        steps,
        total_opl,
        internal_opl,
        final_point: exact_point,
        final_dir: current_dir,
        final_stack: stack,
        power,
    }
}

/// Is direction `u`, leaving a point shared by the faces in `hits` (all from one closed
/// mesh), heading into that mesh's interior?
///
/// - One face (or coplanar faces): inside iff `u · n < 0`.
/// - Convex corner (every face's vertices lie on/behind every other face's plane):
///   inside iff `u · n_f < 0` for all faces (intersection of half-spaces).
/// - Concave corner (all on/in front): inside iff `u · n_f < 0` for any face (union).
/// - Saddle-shaped vertex: `None` (caller falls back to the incoming-direction rule).
fn local_inside(u: Vec3, hits: &[&Triangle]) -> Option<bool> {
    if hits.is_empty() {
        return None;
    }
    let normals: Vec<Vec3> = hits.iter().map(|t| t.normal()).collect();
    let mut convex = true;
    let mut concave = true;
    for (f, nf) in hits.iter().zip(&normals) {
        for g in hits {
            for v in [g.v0, g.v1, g.v2] {
                let tol = 16.0 * offset_bound_fp64(v);
                let s = (v - f.v0).dot(*nf);
                if s > tol {
                    convex = false;
                }
                if s < -tol {
                    concave = false;
                }
            }
        }
    }
    let behind = |n: &Vec3| u.dot(*n) < 0.0;
    if convex {
        Some(normals.iter().all(behind))
    } else if concave {
        Some(normals.iter().any(behind))
    } else {
        None
    }
}

//! Shared geometry + tracers for the 3-medium spliced-block visuals.
//!
//! Geometry: three closed meshes that share faces EXACTLY (no inset, no overlap), as in a
//! cemented assembly exported from CAD as separate STL bodies:
//! - Medium 1 (left trapezoid A,  n = 1.52, priority 10)
//! - Medium 3 (center triangle T, n = 1.25, priority 30)
//! - Medium 2 (right trapezoid B, n = 1.85, priority 20)
//!
//! Two tracers run on the same geometry:
//! - `trace_verified`: the crate's kernel (`trace_ray`, priority stack, co-located surfaces).
//! - `trace_baseline`: a generic fixed-epsilon tracer on the equivalent *conformal* mesh
//!   (each interface stored once with (inside, outside) IOR), with the refractive index kept
//!   as a state variable and the origin advanced by `eps` along the new ray direction.
//!   It contains no scene-specific code: failures are detected only by checking which faces
//!   the `eps` jump stepped over.
#![allow(dead_code)]

use verified_optical_tracer::math::Vec3;
use verified_optical_tracer::medium::{Medium, MediumStack};
use verified_optical_tracer::tracer::{trace_ray, OpticalScene};
use verified_optical_tracer::watertight::{Triangle, WatertightRay};

pub const HALF_H: f64 = 0.40e-3;
pub const HALF_Y: f64 = 0.40e-3;
pub const X_END: f64 = 4.00e-3;
pub const P_TOP: (f64, f64) = (2.00e-3, HALF_H);
pub const P_BL: (f64, f64) = (1.70e-3, -HALF_H);
pub const P_BR: (f64, f64) = (2.30e-3, -HALF_H);
pub const BANDS: usize = 4;

pub const N_A: f64 = 1.52;
pub const N_B: f64 = 1.85;
pub const N_T: f64 = 1.25;

pub struct Region {
    pub medium: Medium,
    pub poly: Vec<(f64, f64)>, // CCW in (x, z)
}

pub fn regions() -> Vec<Region> {
    vec![
        Region {
            medium: Medium::new(1, 10, N_A),
            poly: vec![(0.0, -HALF_H), P_BL, P_TOP, (0.0, HALF_H)],
        },
        Region {
            medium: Medium::new(2, 20, N_B),
            poly: vec![P_BR, (X_END, -HALF_H), (X_END, HALF_H), P_TOP],
        },
        Region {
            medium: Medium::new(3, 30, N_T),
            poly: vec![P_BL, P_BR, P_TOP],
        },
    ]
}

fn side_quads(a: (f64, f64), b: (f64, f64)) -> Vec<(Vec3, Vec3, Vec3)> {
    let mut tris = Vec::new();
    for i in 0..BANDS {
        let t0 = i as f64 / BANDS as f64;
        let t1 = (i + 1) as f64 / BANDS as f64;
        let (x0, z0) = (a.0 + (b.0 - a.0) * t0, a.1 + (b.1 - a.1) * t0);
        let (x1, z1) = (a.0 + (b.0 - a.0) * t1, a.1 + (b.1 - a.1) * t1);
        let a0 = Vec3::new(x0, -HALF_Y, z0);
        let b0 = Vec3::new(x1, -HALF_Y, z1);
        let b1 = Vec3::new(x1, HALF_Y, z1);
        let a1 = Vec3::new(x0, HALF_Y, z0);
        tris.push((a0, a1, b1));
        tris.push((a0, b1, b0));
    }
    tris
}

fn caps(poly: &[(f64, f64)]) -> Vec<(Vec3, Vec3, Vec3)> {
    let mut tris = Vec::new();
    let n = poly.len();
    let f0 = Vec3::new(poly[0].0, -HALF_Y, poly[0].1);
    let k0 = Vec3::new(poly[0].0, HALF_Y, poly[0].1);
    for i in 1..(n - 1) {
        let fi = Vec3::new(poly[i].0, -HALF_Y, poly[i].1);
        let fj = Vec3::new(poly[i + 1].0, -HALF_Y, poly[i + 1].1);
        tris.push((f0, fi, fj));
        let ki = Vec3::new(poly[i].0, HALF_Y, poly[i].1);
        let kj = Vec3::new(poly[i + 1].0, HALF_Y, poly[i + 1].1);
        tris.push((k0, kj, ki));
    }
    tris
}

/// Closed outward-oriented extrusion of a CCW polygon.
pub fn closed_mesh(poly: &[(f64, f64)]) -> Vec<(Vec3, Vec3, Vec3)> {
    let mut tris = Vec::new();
    for e in 0..poly.len() {
        tris.extend(side_quads(poly[e], poly[(e + 1) % poly.len()]));
    }
    tris.extend(caps(poly));
    tris
}

/// Multi-body scene for the verified kernel: three closed meshes with exactly shared faces.
pub fn verified_scene() -> OpticalScene {
    let mut scene = OpticalScene::new();
    for r in regions() {
        scene.add_mesh(r.medium, &closed_mesh(&r.poly));
    }
    scene
}

/// One face of the conformal (single-interface, two-sided) baseline mesh.
#[derive(Clone, Copy)]
pub struct ConformalFace {
    pub tri: Triangle,
    /// IOR on the side opposite to the outward normal.
    pub n_inside: f64,
    /// IOR on the side the normal points to.
    pub n_outside: f64,
}

/// Conformal mesh: shared interfaces are stored once with (inside, outside) IOR.
pub fn conformal_faces() -> Vec<ConformalFace> {
    let regs = regions();
    let mut faces = Vec::new();
    let mut id = 0u32;
    let mut push = |tris: Vec<(Vec3, Vec3, Vec3)>, n_in: f64, n_out: f64, faces: &mut Vec<ConformalFace>| {
        for (a, b, c) in tris {
            faces.push(ConformalFace {
                tri: Triangle::new(a, b, c, 0, id),
                n_inside: n_in,
                n_outside: n_out,
            });
            id += 1;
        }
    };
    for (ri, r) in regs.iter().enumerate() {
        let n = r.poly.len();
        for e in 0..n {
            let a = r.poly[e];
            let b = r.poly[(e + 1) % n];
            // Is the reversed edge part of another region?
            let neighbour = regs.iter().enumerate().find(|(rj, o)| {
                *rj != ri
                    && (0..o.poly.len())
                        .any(|k| o.poly[k] == b && o.poly[(k + 1) % o.poly.len()] == a)
            });
            match neighbour {
                Some((rj, o)) => {
                    if ri < rj {
                        push(side_quads(a, b), r.medium.ior, o.medium.ior, &mut faces);
                    }
                }
                None => push(side_quads(a, b), r.medium.ior, 1.0, &mut faces),
            }
        }
        push(caps(&r.poly), r.medium.ior, 1.0, &mut faces);
    }
    faces
}

/// True IOR at a point (geometric point classification; used only for analysis/tests).
pub fn true_ior_at(p: Vec3) -> f64 {
    if p.y.abs() > HALF_Y {
        return 1.0;
    }
    let mut best: Option<Medium> = None;
    for r in regions() {
        if point_in_convex(&r.poly, (p.x, p.z)) && best.is_none_or(|b| r.medium.priority > b.priority) {
            best = Some(r.medium);
        }
    }
    best.map_or(1.0, |m| m.ior)
}

fn point_in_convex(poly: &[(f64, f64)], q: (f64, f64)) -> bool {
    let n = poly.len();
    (0..n).all(|i| {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        (b.0 - a.0) * (q.1 - a.1) - (b.1 - a.1) * (q.0 - a.0) >= 0.0
    })
}

/// One interaction node (shared by both tracers) for drawing / annotation.
#[derive(Clone, Debug)]
pub struct Node {
    pub point: Vec3,
    pub n_in: f64,
    pub n_out: f64,
    pub is_tir: bool,
    pub inc_deg: f64,
}

#[derive(Clone, Debug)]
pub struct VerifiedTrace {
    pub origin: Vec3,
    pub nodes: Vec<Node>,
    pub final_dir: Vec3,
    pub stack_restored: bool,
    pub hit_limit: bool,
    pub internal_opl: f64,
}

pub const MAX_BOUNCES: usize = 64;

pub fn trace_verified(scene: &OpticalScene, origin: Vec3, dir: Vec3) -> VerifiedTrace {
    let res = trace_ray(scene, origin, dir, MediumStack::new(), MAX_BOUNCES);
    let mut nodes = Vec::new();
    for (i, s) in res.steps.iter().enumerate() {
        let n_in = s.segment_ior;
        let n_out = if s.is_tir {
            n_in
        } else if i + 1 < res.steps.len() {
            res.steps[i + 1].segment_ior
        } else {
            res.final_stack.current_ior()
        };
        nodes.push(Node {
            point: s.point,
            n_in,
            n_out,
            is_tir: s.is_tir,
            inc_deg: s.dir_in.dot(s.normal).abs().clamp(0.0, 1.0).acos().to_degrees(),
        });
    }
    VerifiedTrace {
        origin,
        nodes,
        final_dir: res.final_dir,
        stack_restored: res.final_stack.is_empty(),
        hit_limit: res.steps.len() >= MAX_BOUNCES,
        internal_opl: res.internal_opl,
    }
}

/// What the fixed-epsilon jump did wrong, detected purely from the faces it stepped over.
#[derive(Clone, Debug)]
pub struct Failure {
    pub point: Vec3,
    pub kind: FailureKind,
}

#[derive(Clone, Debug, PartialEq)]
pub enum FailureKind {
    /// The eps jump stepped over an interface into another glass (state IOR now wrong).
    SkippedInterface { state_n: f64, true_n: f64 },
    /// The eps jump left the glass entirely while the state still says glass.
    PunchOut { state_n: f64 },
    /// Refracted out using the (wrong) state IOR where the true IOR gives TIR.
    MissedTir { inc_deg: f64, state_n: f64, true_n: f64 },
    /// Totally reflected using the (wrong) state IOR where the true IOR transmits.
    SpuriousTir { inc_deg: f64, state_n: f64, true_n: f64 },
}

#[derive(Clone, Debug)]
pub struct BaselineTrace {
    pub origin: Vec3,
    pub nodes: Vec<Node>,
    pub final_dir: Vec3,
    pub failures: Vec<Failure>,
}

impl BaselineTrace {
    pub fn skipped(&self) -> bool {
        !self.failures.is_empty()
    }
    pub fn punch_out(&self) -> bool {
        self.failures.iter().any(|f| matches!(f.kind, FailureKind::PunchOut { .. }))
    }
    pub fn missed_tir(&self) -> bool {
        self.failures.iter().any(|f| matches!(f.kind, FailureKind::MissedTir { .. }))
    }
    pub fn wrong_ior_physics(&self) -> bool {
        self.failures.iter().any(|f| {
            matches!(f.kind, FailureKind::MissedTir { .. } | FailureKind::SpuriousTir { .. })
        })
    }
}

fn tir(n1: f64, n2: f64, cos_i: f64) -> bool {
    let eta = n1 / n2;
    eta * eta * (1.0 - cos_i * cos_i).max(0.0) > 1.0
}

/// Generic fixed-epsilon baseline on the conformal mesh (see module docs).
pub fn trace_baseline(faces: &[ConformalFace], origin: Vec3, dir: Vec3, eps: f64) -> BaselineTrace {
    let mut pos = origin;
    let mut d = dir.normalize();
    let mut state_n = 1.0f64; // what the tracer believes
    let mut true_n = 1.0f64; // where the ray geometrically is
    let mut nodes = Vec::new();
    let mut failures = Vec::new();

    for _ in 0..MAX_BOUNCES {
        let ray = WatertightRay::new(pos, d);
        let mut best: Option<(usize, f64, Vec3)> = None;
        for (i, f) in faces.iter().enumerate() {
            let cap = best.map_or(f64::INFINITY, |b| b.1);
            if let Some(h) = ray.intersect_triangle(&f.tri, cap) {
                best = Some((i, h.t, h.point));
            }
        }
        let Some((fi, _t, pt)) = best else { break };
        let face = faces[fi];
        let nrm = face.tri.normal();
        let c = d.dot(nrm);
        let (n_inc, n_far) = if c < 0.0 { (nrm, face.n_inside) } else { (-nrm, face.n_outside) };
        let cos_i = c.abs().clamp(0.0, 1.0);
        let inc_deg = cos_i.acos().to_degrees();

        let tir_state = tir(state_n, n_far, cos_i);
        let tir_true = tir(true_n, n_far, cos_i);
        if (state_n - true_n).abs() > 1e-12 {
            if !tir_state && tir_true {
                failures.push(Failure { point: pt, kind: FailureKind::MissedTir { inc_deg, state_n, true_n } });
            } else if tir_state && !tir_true {
                failures.push(Failure { point: pt, kind: FailureKind::SpuriousTir { inc_deg, state_n, true_n } });
            }
        }

        let n_before = state_n;
        if tir_state {
            d = (d + (2.0 * cos_i) * n_inc).normalize();
            nodes.push(Node { point: pt, n_in: n_before, n_out: n_before, is_tir: true, inc_deg });
        } else {
            let eta = state_n / n_far;
            let sin2_t = eta * eta * (1.0 - cos_i * cos_i).max(0.0);
            let cos_t = (1.0 - sin2_t).max(0.0).sqrt();
            d = (eta * d + (eta * cos_i - cos_t) * n_inc).normalize();
            state_n = n_far;
            true_n = n_far;
            nodes.push(Node { point: pt, n_in: n_before, n_out: n_far, is_tir: false, inc_deg });
        }

        // Which faces does the fixed-eps jump step over?
        let jump = WatertightRay::new(pt, d);
        let mut crossed: Vec<(f64, usize)> = faces
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != fi)
            .filter_map(|(i, f)| jump.intersect_triangle(&f.tri, eps).map(|h| (h.t, i)))
            .collect();
        crossed.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        for (_, i) in crossed {
            let f = faces[i];
            let far = if d.dot(f.tri.normal()) < 0.0 { f.n_inside } else { f.n_outside };
            if (far - true_n).abs() > 1e-12 {
                true_n = far;
                let kind = if (true_n - 1.0).abs() < 1e-12 && (state_n - 1.0).abs() > 1e-12 {
                    FailureKind::PunchOut { state_n }
                } else {
                    FailureKind::SkippedInterface { state_n, true_n }
                };
                failures.push(Failure { point: pt, kind });
            }
        }
        pos = pt + d * eps;
    }

    BaselineTrace { origin, nodes, final_dir: d, failures }
}

/// Max distance between corresponding nodes when both paths have the same node count.
pub fn path_deviation(a: &[Node], b: &[Node]) -> Option<f64> {
    if a.len() != b.len() {
        return None;
    }
    Some(a.iter().zip(b).map(|(p, q)| (p.point - q.point).norm()).fold(0.0, f64::max))
}

pub fn ray_dir_deg(deg: f64) -> Vec3 {
    let r = deg.to_radians();
    Vec3::new(r.cos(), 0.0, r.sin())
}

pub fn xml_escape(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

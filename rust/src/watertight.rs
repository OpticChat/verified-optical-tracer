//! Woop et al. (2013) Watertight Ray/Triangle Intersection in FP64.
//!
//! Reference: Sven Woop, Carsten Benthin, and Ingo Wald,
//! *"Watertight Ray/Triangle Intersection"*, Journal of Computer Graphics Techniques (JCGT),
//! Vol. 2, No. 1, 2013.
//!
//! Key watertightness properties:
//! 1. Each vertex is transformed into the ray's sheared coordinate space independently
//!    of which triangle references it, so shared vertices produce bitwise-identical 2D
//!    projected coordinates across all incident triangles.
//! 2. Edge functions satisfy exact antisymmetry `e(P, Q) == -e(Q, P)` in IEEE-754 FP64,
//!    preventing cracks along shared edges.
//! 3. Deterministic `(mesh_id, primitive_id)` tie-breaking makes the primary hit
//!    reproducible; the tracer then gathers *all* co-located surfaces and resolves at most
//!    one boundary event per mesh, so a shared edge/vertex never yields a double event.

use crate::math::Vec3;

/// A single triangle primitive in an STL mesh.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Triangle {
    pub v0: Vec3,
    pub v1: Vec3,
    pub v2: Vec3,
    pub mesh_id: u32,
    pub primitive_id: u32,
}

impl Triangle {
    #[inline]
    pub const fn new(v0: Vec3, v1: Vec3, v2: Vec3, mesh_id: u32, primitive_id: u32) -> Self {
        Self {
            v0,
            v1,
            v2,
            mesh_id,
            primitive_id,
        }
    }

    /// Outward geometric unit normal following right-hand winding `(v1 - v0) × (v2 - v0)`.
    #[inline]
    pub fn normal(&self) -> Vec3 {
        (self.v1 - self.v0).cross(self.v2 - self.v0).normalize()
    }

    /// Unnormalized geometric normal `(v1 - v0) × (v2 - v0)`.
    #[inline]
    pub fn raw_normal(&self) -> Vec3 {
        (self.v1 - self.v0).cross(self.v2 - self.v0)
    }

    /// Unique primitive identifier `(mesh_id, primitive_id)`.
    #[inline]
    pub const fn id(&self) -> (u32, u32) {
        (self.mesh_id, self.primitive_id)
    }

    /// Euclidean distance from `p` to the closest point of the triangle
    /// (Ericson, *Real-Time Collision Detection*, §5.1.5).
    pub fn distance_to(&self, p: Vec3) -> f64 {
        let (a, b, c) = (self.v0, self.v1, self.v2);
        let ab = b - a;
        let ac = c - a;
        let ap = p - a;
        let d1 = ab.dot(ap);
        let d2 = ac.dot(ap);
        if d1 <= 0.0 && d2 <= 0.0 {
            return ap.norm();
        }
        let bp = p - b;
        let d3 = ab.dot(bp);
        let d4 = ac.dot(bp);
        if d3 >= 0.0 && d4 <= d3 {
            return bp.norm();
        }
        let vc = d1 * d4 - d3 * d2;
        if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
            let v = d1 / (d1 - d3);
            return (p - (a + ab * v)).norm();
        }
        let cp = p - c;
        let d5 = ab.dot(cp);
        let d6 = ac.dot(cp);
        if d6 >= 0.0 && d5 <= d6 {
            return cp.norm();
        }
        let vb = d5 * d2 - d1 * d6;
        if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
            let w = d2 / (d2 - d6);
            return (p - (a + ac * w)).norm();
        }
        let va = d3 * d6 - d5 * d4;
        if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
            let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
            return (p - (b + (c - b) * w)).norm();
        }
        let denom = 1.0 / (va + vb + vc);
        let v = vb * denom;
        let w = vc * denom;
        (p - (a + ab * v + ac * w)).norm()
    }
}

/// Precomputed Woop (2013) sheared ray coordinate frame.
#[derive(Copy, Clone, Debug)]
pub struct WatertightRay {
    pub origin: Vec3,
    pub dir: Vec3,
    kx: usize,
    ky: usize,
    kz: usize,
    sx: f64,
    sy: f64,
    sz: f64,
}

impl WatertightRay {
    /// Construct a sheared coordinate frame mapping the ray to the `+z` axis through the origin.
    #[inline]
    pub fn new(origin: Vec3, dir: Vec3) -> Self {
        let ax = dir.x.abs();
        let ay = dir.y.abs();
        let az = dir.z.abs();

        // Major axis kz = argmax(|dir|)
        let kz = if ay > ax {
            if az > ay {
                2
            } else {
                1
            }
        } else if az > ax {
            2
        } else {
            0
        };

        let mut kx = (kz + 1) % 3;
        let mut ky = (kx + 1) % 3;

        // Preserve winding orientation when dir[kz] < 0
        let d_kz = dir.component(kz);
        if d_kz < 0.0 {
            std::mem::swap(&mut kx, &mut ky);
        }

        let sz = 1.0 / d_kz;
        let sx = dir.component(kx) * sz;
        let sy = dir.component(ky) * sz;

        Self {
            origin,
            dir,
            kx,
            ky,
            kz,
            sx,
            sy,
            sz,
        }
    }

    /// Watertight ray/triangle intersection (double-sided for non-sequential entry/exit).
    ///
    /// Returns `Some(TriangleHit)` if the ray intersects `tri` at `0 < t <= t_max`.
    #[inline]
    pub fn intersect_triangle(&self, tri: &Triangle, t_max: f64) -> Option<TriangleHit> {
        // 1. Translate vertices relative to ray origin (per-vertex, triangle-independent)
        let a = tri.v0 - self.origin;
        let b = tri.v1 - self.origin;
        let c = tri.v2 - self.origin;

        // 2. Permute and shear into 2D ray-aligned plane
        let a_kz = a.component(self.kz);
        let b_kz = b.component(self.kz);
        let c_kz = c.component(self.kz);

        let ax = a.component(self.kx) - self.sx * a_kz;
        let ay = a.component(self.ky) - self.sy * a_kz;
        let bx = b.component(self.kx) - self.sx * b_kz;
        let by = b.component(self.ky) - self.sy * b_kz;
        let cx = c.component(self.kx) - self.sx * c_kz;
        let cy = c.component(self.ky) - self.sy * c_kz;

        // 3. Scaled barycentric edge functions: e(P, Q) = Px*Qy - Py*Qx == -e(Q, P)
        let u = cx * by - cy * bx;
        let v = ax * cy - ay * cx;
        let w = bx * ay - by * ax;

        // Watertight inclusive inside test (handles both front- and back-facing triangles)
        if (u < 0.0 || v < 0.0 || w < 0.0) && (u > 0.0 || v > 0.0 || w > 0.0) {
            return None;
        }

        let det = u + v + w;
        if det == 0.0 {
            return None;
        }

        // 4. Scaled depth along ray
        let az = self.sz * a_kz;
        let bz = self.sz * b_kz;
        let cz = self.sz * c_kz;
        let t_scaled = u * az + v * bz + w * cz;

        // Sign-consistent range test without premature division
        if det > 0.0 {
            if t_scaled <= 0.0 || t_scaled > t_max * det {
                return None;
            }
        } else if t_scaled >= 0.0 || t_scaled < t_max * det {
            return None;
        }

        let inv_det = 1.0 / det;
        let b0 = u * inv_det;
        let b1 = v * inv_det;
        let b2 = w * inv_det;
        let t = t_scaled * inv_det;

        if !t.is_finite() || t <= 0.0 {
            return None;
        }

        // Compute hit point directly along the ray to avoid lateral vertex cancellation
        // when triangles span large extents relative to thin slab thicknesses.
        let point = self.origin + self.dir * t;

        Some(TriangleHit {
            t,
            point,
            v0: tri.v0,
            v1: tri.v1,
            v2: tri.v2,
            normal: tri.normal(),
            barycentric: [b0, b1, b2],
            mesh_id: tri.mesh_id,
            primitive_id: tri.primitive_id,
        })
    }

    /// Find the closest watertight hit across a slice of triangles, skipping an optional
    /// `(mesh_id, primitive_id)` to prevent zero-distance self-intersection on the same face.
    ///
    /// Exact-`t` ties are broken deterministically by `(mesh_id, primitive_id)`, so the
    /// returned *primary* hit is reproducible. Note: this returns at most one hit by
    /// construction; whether a shared edge produces a spurious *second* boundary event is a
    /// property of the tracer loop (see `tracer::trace_ray` and its property tests).
    pub fn intersect_mesh(
        &self,
        triangles: &[Triangle],
        skip_primitive: Option<(u32, u32)>,
    ) -> Option<TriangleHit> {
        match skip_primitive {
            Some(s) => self.intersect_mesh_excluding(triangles, &[s]),
            None => self.intersect_mesh_excluding(triangles, &[]),
        }
    }

    /// Closest hit, skipping every primitive listed in `skip`.
    pub fn intersect_mesh_excluding(
        &self,
        triangles: &[Triangle],
        skip: &[(u32, u32)],
    ) -> Option<TriangleHit> {
        let mut best: Option<TriangleHit> = None;

        for tri in triangles {
            if skip.contains(&tri.id()) {
                continue;
            }

            let t_cap = best.map_or(f64::INFINITY, |h| h.t);
            if let Some(hit) = self.intersect_triangle(tri, t_cap) {
                let take = match best {
                    None => true,
                    Some(prev) => {
                        if hit.t < prev.t {
                            true
                        } else if hit.t == prev.t {
                            (hit.mesh_id, hit.primitive_id) < (prev.mesh_id, prev.primitive_id)
                        } else {
                            false
                        }
                    }
                };
                if take {
                    best = Some(hit);
                }
            }
        }

        best
    }

    /// All hits with `0 < t <= t_limit`, skipping primitives in `skip`, sorted by
    /// `(t, mesh_id, primitive_id)`. Used to gather co-located surfaces (coincident faces,
    /// shared edges/vertices across meshes) that must be processed as one event.
    pub fn hits_up_to(
        &self,
        triangles: &[Triangle],
        skip: &[(u32, u32)],
        t_limit: f64,
    ) -> Vec<TriangleHit> {
        let mut hits: Vec<TriangleHit> = triangles
            .iter()
            .filter(|tri| !skip.contains(&tri.id()))
            .filter_map(|tri| self.intersect_triangle(tri, t_limit))
            .collect();
        hits.sort_by(|a, b| {
            a.t.partial_cmp(&b.t)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then((a.mesh_id, a.primitive_id).cmp(&(b.mesh_id, b.primitive_id)))
        });
        hits
    }
}

/// Result of a watertight ray/triangle intersection.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct TriangleHit {
    /// Distance parameter along the ray (`origin + t * dir`).
    pub t: f64,
    /// Intersection point along the ray (`origin + t * dir`).
    pub point: Vec3,
    /// Reference vertex on the hit triangle plane for unbiased plane-distance evaluation.
    pub v0: Vec3,
    /// Remaining triangle vertices (used for local corner convexity tests).
    pub v1: Vec3,
    pub v2: Vec3,
    /// Outward unit geometric normal of the hit triangle.
    pub normal: Vec3,
    /// Barycentric weights `[b0, b1, b2]` summing to `1.0`.
    pub barycentric: [f64; 3],
    pub mesh_id: u32,
    pub primitive_id: u32,
}

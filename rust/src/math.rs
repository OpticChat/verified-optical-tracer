//! Double-precision 3D vector algebra and IEEE-754 FP64 adaptive ULP ray origin offset.
//!
//! Implements the floating-point mantissa stepping technique from Wächter & Binder (2019),
//! *Ray Tracing Gems*, Chapter 6 ("A Fast and Robust Method for Avoiding Self-Intersection"),
//! adapted to IEEE-754 binary64 (`f64`) via `f64::to_bits` / `f64::from_bits`.

use std::ops::{Add, AddAssign, Mul, Neg, Sub, SubAssign};

/// 3D vector in double-precision (`f64`).
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    #[inline]
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    #[inline]
    pub const fn zero() -> Self {
        Self {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        }
    }

    #[inline]
    pub fn dot(self, rhs: Self) -> f64 {
        self.x * rhs.x + self.y * rhs.y + self.z * rhs.z
    }

    #[inline]
    pub fn cross(self, rhs: Self) -> Self {
        Self {
            x: self.y * rhs.z - self.z * rhs.y,
            y: self.z * rhs.x - self.x * rhs.z,
            z: self.x * rhs.y - self.y * rhs.x,
        }
    }

    #[inline]
    pub fn norm_sq(self) -> f64 {
        self.dot(self)
    }

    #[inline]
    pub fn norm(self) -> f64 {
        self.norm_sq().sqrt()
    }

    #[inline]
    pub fn normalize(self) -> Self {
        let len = self.norm();
        debug_assert!(len > 0.0, "cannot normalize zero-length vector");
        Self {
            x: self.x / len,
            y: self.y / len,
            z: self.z / len,
        }
    }

    #[inline]
    pub fn component(self, axis: usize) -> f64 {
        match axis {
            0 => self.x,
            1 => self.y,
            2 => self.z,
            _ => unreachable!("axis index out of range"),
        }
    }

    #[inline]
    pub fn to_array(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }
}

impl Add for Vec3 {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl AddAssign for Vec3 {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        self.x += rhs.x;
        self.y += rhs.y;
        self.z += rhs.z;
    }
}

impl Sub for Vec3 {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl SubAssign for Vec3 {
    #[inline]
    fn sub_assign(&mut self, rhs: Self) {
        self.x -= rhs.x;
        self.y -= rhs.y;
        self.z -= rhs.z;
    }
}

impl Mul<f64> for Vec3 {
    type Output = Self;
    #[inline]
    fn mul(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s, self.z * s)
    }
}

impl Mul<Vec3> for f64 {
    type Output = Vec3;
    #[inline]
    fn mul(self, v: Vec3) -> Vec3 {
        Vec3::new(self * v.x, self * v.y, self * v.z)
    }
}

impl Neg for Vec3 {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}

// Power-of-two constants derived from the IEEE-754 binary64 layout
// (Wächter & Binder 2019, Ray Tracing Gems Ch. 6, adapted to FP64):
// - Near zero (|p| < 1.0), a fixed linear step of 256 ULPs of 1.0 = 2^-44 (~5.68e-14 m)
//   is used. NOTE: this *is* an absolute tolerance (a tiny, documented epsilon); it is
//   ~176,000x smaller than a 10 nm (1e-8 m) optical film, but it is not zero.
// - For |p| >= 1.0, exact 256-ULP mantissa stepping scales automatically with
//   coordinate magnitude (e.g. ~4.66e-10 m at |p| = 1e4 m).
const ORIGIN_THRESHOLD: f64 = 1.0;
const FLOAT_SCALE: f64 = 5.684_341_886_080_802e-14; // 2^-44 = 256 * ULP(1.0)
const INT_SCALE: f64 = 256.0; // 2^8 ULPs in binary64

/// Shift a single IEEE-754 `f64` coordinate by up to 256 ULPs along the direction
/// indicated by the signed normal component `n_comp`.
///
/// Near the origin (`|p_comp| < 1.0`), where ULP spacing becomes sub-atomic, a
/// continuous linear fallback of `2^-44` (~5.68e-14 m) is used so the transition at
/// `|p| = 1.0` is continuous.
#[inline]
fn offset_component_fp64(p_comp: f64, n_comp: f64) -> f64 {
    if p_comp.abs() < ORIGIN_THRESHOLD {
        p_comp + FLOAT_SCALE * n_comp
    } else {
        let of_i = (INT_SCALE * n_comp) as i64;
        let bits = p_comp.to_bits() as i64;
        let shifted = if p_comp < 0.0 {
            bits.wrapping_sub(of_i)
        } else {
            bits.wrapping_add(of_i)
        };
        f64::from_bits(shifted as u64)
    }
}

/// Adaptively offsets a ray origin `p` along surface normal `n` using IEEE-754 FP64
/// mantissa (ULP) stepping.
///
/// Unlike a hardcoded global `EPSILON`, this scales automatically with coordinate
/// magnitude (`1e-8` m thin coatings near the origin up to `1e4` m scene coordinates).
/// Below `|p| = 1.0` it degrades to a fixed `2^-44` m step (see module constants).
#[inline]
pub fn offset_ray_fp64(p: Vec3, n: Vec3) -> Vec3 {
    Vec3::new(
        offset_component_fp64(p.x, n.x),
        offset_component_fp64(p.y, n.y),
        offset_component_fp64(p.z, n.z),
    )
}

/// Per-component upper bound of the displacement `offset_ray_fp64` may apply at `p_comp`.
#[inline]
fn offset_component_bound(p_comp: f64) -> f64 {
    let a = p_comp.abs();
    if a < ORIGIN_THRESHOLD {
        FLOAT_SCALE
    } else {
        f64::from_bits(a.to_bits() + INT_SCALE as u64) - a
    }
}

/// Euclidean upper bound on the distance `offset_ray_fp64(p, n)` can move `p` for any unit `n`.
///
/// The tracer uses this as its *co-location resolution*: surfaces whose intersections with
/// a ray lie closer together than this bound cannot be separated by the origin offset, so
/// they are processed as one simultaneous boundary event (e.g. cemented faces shared by two
/// meshes, or a 3-medium edge).
#[inline]
pub fn offset_bound_fp64(p: Vec3) -> f64 {
    let bx = offset_component_bound(p.x);
    let by = offset_component_bound(p.y);
    let bz = offset_component_bound(p.z);
    (bx * bx + by * by + bz * bz).sqrt()
}

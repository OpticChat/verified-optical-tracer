//! Stateless priority-ordered medium stack (mirrors `lean/VerifiedOptics/MediumState.lean`)
//! and Snell/Fresnel optical interface physics.

use crate::math::Vec3;

/// Optical medium descriptor matching Lean 4 `VerifiedOptics.Medium`.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Medium {
    pub id: u32,
    pub priority: u32,
    pub ior: f64,
}

impl Medium {
    #[inline]
    pub const fn new(id: u32, priority: u32, ior: f64) -> Self {
        Self { id, priority, ior }
    }

    /// Ambient vacuum medium (priority 0, IOR 1.0).
    #[inline]
    pub const fn vacuum() -> Self {
        Self {
            id: 0,
            priority: 0,
            ior: 1.0,
        }
    }
}

/// Boundary crossing event matching Lean 4 `VerifiedOptics.BoundaryEvent`.
#[derive(Copy, Clone, Debug, PartialEq)]
pub enum BoundaryEvent {
    Enter(Medium),
    Exit(Medium),
}

/// Priority-ordered medium stack sorted in non-increasing order of `priority`.
///
/// Mirrors `VerifiedOptics.MediumStack` in Lean 4 (same `insert` / `remove` algorithms;
/// the correspondence is checked by the model-based property test
/// `prop_medium_stack_matches_reference_model`, not by code extraction):
/// - `stack[0]` is always the highest-priority active medium.
/// - An empty stack represents ambient vacuum (`ior = 1.0`, `priority = 0`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MediumStack {
    entries: Vec<Medium>,
}

impl MediumStack {
    /// Creates an empty medium stack representing ambient vacuum.
    #[inline]
    pub fn new() -> Self {
        Self {
            entries: Vec::new(),
        }
    }

    /// Returns `true` if the ray is currently in ambient vacuum (no active media).
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Number of nested active media currently enclosing the ray.
    #[inline]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Active refractive index (highest-priority medium, or `1.0` for vacuum).
    #[inline]
    pub fn current_ior(&self) -> f64 {
        self.entries.first().map_or(1.0, |m| m.ior)
    }

    /// Priority of the active top medium, or `0` if in ambient vacuum.
    #[inline]
    pub fn top_priority(&self) -> u32 {
        self.entries.first().map_or(0, |m| m.priority)
    }

    /// Active top medium, if any.
    #[inline]
    pub fn top(&self) -> Option<Medium> {
        self.entries.first().copied()
    }

    /// Read-only view of the underlying priority-sorted entries.
    #[inline]
    pub fn entries(&self) -> &[Medium] {
        &self.entries
    }

    /// Returns `true` if a medium with `id` is currently active.
    #[inline]
    pub fn contains(&self, id: u32) -> bool {
        self.entries.iter().any(|m| m.id == id)
    }

    /// Insert `m` maintaining descending priority order (same algorithm as Lean 4 `insertMedium`).
    pub fn insert(&mut self, m: Medium) {
        let pos = self
            .entries
            .iter()
            .position(|existing| m.priority >= existing.priority)
            .unwrap_or(self.entries.len());
        self.entries.insert(pos, m);
    }

    /// Remove the first medium with matching `id` (same algorithm as Lean 4 `removeMedium`).
    pub fn remove(&mut self, id: u32) {
        if let Some(pos) = self.entries.iter().position(|existing| existing.id == id) {
            self.entries.remove(pos);
        }
    }

    /// State transition matching Lean 4 `VerifiedOptics.step`.
    pub fn step(&mut self, event: BoundaryEvent) {
        match event {
            BoundaryEvent::Enter(m) => self.insert(m),
            BoundaryEvent::Exit(m) => self.remove(m.id),
        }
    }

    /// Non-mutating version of `step`, returning the next stack state.
    pub fn stepped(&self, event: BoundaryEvent) -> Self {
        let mut next = self.clone();
        next.step(event);
        next
    }

    /// Apply a batch of simultaneous events (one per distinct medium). For distinct
    /// priorities the result does not depend on the order (Lean: `insert_comm`,
    /// `overlapping_exit_order_invariance`).
    pub fn stepped_all(&self, events: &[BoundaryEvent]) -> Self {
        let mut next = self.clone();
        for &e in events {
            next.step(e);
        }
        next
    }
}

/// Physical outcome of an unpolarized ray interacting with a dielectric boundary.
#[derive(Clone, Debug)]
pub struct InterfaceInteraction {
    /// Boundary events applied when transmitting (several for co-located surfaces,
    /// none for a tangential graze of a single closed mesh).
    pub events: Vec<BoundaryEvent>,
    /// Refractive index of the incident medium (`n1`).
    pub n1: f64,
    /// Refractive index of the transmitted medium (`n2`).
    pub n2: f64,
    /// Unpolarized Fresnel power reflectance `R` in `[0.0, 1.0]`.
    pub reflectance: f64,
    /// Transmittance, defined as `T = 1.0 - R` (lossless dielectric interface).
    pub transmittance: f64,
    /// `true` if Total Internal Reflection (TIR) occurred (`R == 1.0`, `T == 0.0`).
    pub is_tir: bool,
    /// Unit reflected ray direction.
    pub reflected_dir: Vec3,
    /// Unit refracted ray direction (`None` under TIR).
    pub refracted_dir: Option<Vec3>,
    /// Normal direction along which to offset the ray origin if reflecting.
    pub reflect_offset_normal: Vec3,
    /// Normal direction along which to offset the ray origin if transmitting.
    pub transmit_offset_normal: Vec3,
    /// Medium stack state after transmitting across the boundary.
    pub transmitted_stack: MediumStack,
}

/// Entry/exit event for a single closed mesh, from `dot(ray_dir, outward_normal)`:
/// `< 0` entering, `>= 0` exiting.
#[inline]
pub fn event_for(ray_dir: Vec3, outward_normal: Vec3, mesh_medium: Medium) -> BoundaryEvent {
    if ray_dir.dot(outward_normal) < 0.0 {
        BoundaryEvent::Enter(mesh_medium)
    } else {
        BoundaryEvent::Exit(mesh_medium)
    }
}

/// Snell / TIR / unpolarized Fresnel at a boundary of a single mesh with outward
/// geometric normal `outward_normal`.
pub fn evaluate_interface(
    ray_dir: Vec3,
    outward_normal: Vec3,
    mesh_medium: Medium,
    current_stack: &MediumStack,
) -> InterfaceInteraction {
    let ev = event_for(ray_dir, outward_normal, mesh_medium);
    evaluate_interface_events(ray_dir, outward_normal, &[ev], current_stack)
}

/// Snell / TIR / unpolarized Fresnel at a (possibly multi-mesh) boundary.
///
/// `n1` is the current top-of-stack IOR, `n2` the top-of-stack IOR after applying all
/// `events`. `geometric_normal` may face either way; it is oriented against the ray.
pub fn evaluate_interface_events(
    ray_dir: Vec3,
    geometric_normal: Vec3,
    events: &[BoundaryEvent],
    current_stack: &MediumStack,
) -> InterfaceInteraction {
    let cos_raw = ray_dir.dot(geometric_normal);
    // Normal on the incident side (pointing against the ray).
    let n_incident = if cos_raw < 0.0 {
        geometric_normal
    } else {
        -geometric_normal
    };
    let cos_i = cos_raw.abs().clamp(0.0, 1.0);
    let transmit_offset_normal = -n_incident;
    let reflect_offset_normal = n_incident;

    let transmitted_stack = current_stack.stepped_all(events);
    let n1 = current_stack.current_ior();
    let n2 = transmitted_stack.current_ior();

    let reflected_dir = (ray_dir + (2.0 * cos_i) * n_incident).normalize();

    let eta = n1 / n2;
    let sin2_i = (1.0 - cos_i * cos_i).max(0.0);
    let sin2_t = eta * eta * sin2_i;

    if sin2_t > 1.0 {
        // Total Internal Reflection (TIR): R = 1, T = 0
        return InterfaceInteraction {
            events: events.to_vec(),
            n1,
            n2,
            reflectance: 1.0,
            transmittance: 0.0,
            is_tir: true,
            reflected_dir,
            refracted_dir: None,
            reflect_offset_normal,
            transmit_offset_normal,
            transmitted_stack,
        };
    }

    let cos_t = (1.0 - sin2_t).max(0.0).sqrt();
    let rs_denom = n1 * cos_i + n2 * cos_t;
    let rp_denom = n1 * cos_t + n2 * cos_i;

    let rs = if rs_denom == 0.0 {
        0.0
    } else {
        (n1 * cos_i - n2 * cos_t) / rs_denom
    };
    let rp = if rp_denom == 0.0 {
        0.0
    } else {
        (n1 * cos_t - n2 * cos_i) / rp_denom
    };

    let reflectance = (0.5 * (rs * rs + rp * rp)).clamp(0.0, 1.0);
    let transmittance = 1.0 - reflectance;

    let refracted_dir = (eta * ray_dir + (eta * cos_i - cos_t) * n_incident).normalize();

    InterfaceInteraction {
        events: events.to_vec(),
        n1,
        n2,
        reflectance,
        transmittance,
        is_tir: false,
        reflected_dir,
        refracted_dir: Some(refracted_dir),
        reflect_offset_normal,
        transmit_offset_normal,
        transmitted_stack,
    }
}

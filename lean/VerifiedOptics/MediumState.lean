/-
  VerifiedOptics/MediumState.lean
  Formal verification of the priority-ordered non-sequential optical medium stack.

  Zero `sorry` placeholders; `#print axioms` reports only Lean's standard axioms.

  Scope (stated honestly): these are combinatorial properties of the medium-stack state
  machine (insert / remove on a priority-sorted list). They do NOT cover floating-point
  geometry, ray/triangle intersection, or Fresnel/Snell physics; those are exercised by the
  Rust property-based tests. The Rust `MediumStack` implements the same algorithms and is
  checked against a literal reference model by `prop_medium_stack_matches_reference_model`.
-/

namespace VerifiedOptics

/-- Optical medium descriptor (same fields as Rust `verified_optical_tracer::medium::Medium`). -/
structure Medium where
  id       : Nat
  priority : Nat
  ior      : Float
  deriving Repr

/-- Active nested media ordered in descending priority (head = highest-priority active medium). -/
abbrev MediumStack := List Medium

/-- Boundary crossing event determined geometrically by `dot(ray.dir, outward_normal)`. -/
inductive BoundaryEvent where
  | Enter (m : Medium)
  | Exit  (m : Medium)

/-- Insert a medium into `stack` preserving descending priority order. -/
def insertMedium (m : Medium) : MediumStack → MediumStack
  | []      => [m]
  | x :: xs =>
      if m.priority >= x.priority then
        m :: x :: xs
      else
        x :: insertMedium m xs

/-- Remove the first occurrence of the medium with identifier `targetId`. -/
def removeMedium (targetId : Nat) : MediumStack → MediumStack
  | []      => []
  | x :: xs =>
      if x.id == targetId then
        xs
      else
        x :: removeMedium targetId xs

/-- Pure state transition function for boundary crossings. -/
def step (stack : MediumStack) (event : BoundaryEvent) : MediumStack :=
  match event with
  | BoundaryEvent.Enter m => insertMedium m stack
  | BoundaryEvent.Exit  m => removeMedium m.id stack

/-- Priority of the active top medium, or `0` for ambient vacuum (empty stack). -/
def topPriority : MediumStack → Nat
  | []     => 0
  | x :: _ => x.priority

/-- Predicate stating that `stack` is sorted in non-increasing order of `priority`. -/
def PrioritySorted : MediumStack → Prop
  | []           => True
  | [_]          => True
  | x :: y :: xs => x.priority >= y.priority ∧ PrioritySorted (y :: xs)

/--
  Helper lemma: if `m.id` does not occur anywhere in `stack`, then inserting `m`
  at any priority position and subsequently removing `m.id` restores `stack` identically.
-/
theorem remove_insert_general (stack : MediumStack) (m : Medium)
    (h_fresh : ∀ x ∈ stack, x.id ≠ m.id) :
    removeMedium m.id (insertMedium m stack) = stack := by
  induction stack with
  | nil =>
      simp [insertMedium, removeMedium]
  | cons x xs ih =>
      have hx_ne : x.id ≠ m.id := h_fresh x (List.mem_cons_self)
      have hxs_fresh : ∀ y ∈ xs, y.id ≠ m.id := by
        intro y hy
        exact h_fresh y (List.mem_cons_of_mem x hy)
      unfold insertMedium
      split
      · simp [removeMedium]
      · simp [removeMedium, hx_ne, ih hxs_fresh]

/--
  Theorem 1 (`enter_exit_invariance`):
  For any medium `m` whose `id` is unique (absent from `stack`) and whose `priority`
  strictly exceeds all media currently in `stack`, executing `Enter m` followed by
  `Exit m` strictly restores the original `MediumStack`.
-/
theorem enter_exit_invariance (stack : MediumStack) (m : Medium)
    (h_unique : ∀ x ∈ stack, x.id ≠ m.id)
    (h_prio   : ∀ x ∈ stack, m.priority > x.priority) :
    step (step stack (BoundaryEvent.Enter m)) (BoundaryEvent.Exit m) = stack := by
  cases stack with
  | nil =>
      simp [step, insertMedium, removeMedium]
  | cons x xs =>
      have hgt : m.priority > x.priority := h_prio x (List.mem_cons_self)
      have hge : m.priority >= x.priority := Nat.le_of_lt hgt
      simp [step, insertMedium, removeMedium, hge]

/--
  Theorem 1b (`enter_exit_invariance_arbitrary_priority`):
  Even when `m` has an arbitrary priority (lower or higher than existing media),
  `Enter m` followed by `Exit m` still strictly restores `stack` provided `m.id` is unique.
-/
theorem enter_exit_invariance_arbitrary_priority (stack : MediumStack) (m : Medium)
    (h_unique : ∀ x ∈ stack, x.id ≠ m.id) :
    step (step stack (BoundaryEvent.Enter m)) (BoundaryEvent.Exit m) = stack := by
  simp only [step]
  exact remove_insert_general stack m h_unique

/--
  Theorem 2 (`insert_preserves_top_priority`):
  Inserting any medium `m` into `stack` never decreases the top active priority,
  guaranteeing local monotonicity of optical medium arbitration.
-/
theorem insert_preserves_top_priority (stack : MediumStack) (m : Medium) :
    topPriority (insertMedium m stack) >= topPriority stack := by
  cases stack with
  | nil =>
      simp [insertMedium, topPriority]
  | cons x xs =>
      unfold insertMedium
      split
      · rename_i hge
        simpa [topPriority] using hge
      · simp [topPriority]

/--
  Theorem 3 (`insert_preserves_sorted`):
  Inserting any medium `m` into a priority-sorted stack yields a priority-sorted stack.
-/
theorem insert_preserves_sorted (stack : MediumStack) (m : Medium)
    (h_sorted : PrioritySorted stack) :
    PrioritySorted (insertMedium m stack) := by
  induction stack with
  | nil =>
      simp [insertMedium, PrioritySorted]
  | cons x xs ih =>
      unfold insertMedium
      split
      · rename_i hge
        exact ⟨hge, h_sorted⟩
      · rename_i hnot
        have hlt : x.priority >= m.priority := by omega
        cases xs with
        | nil =>
            simp [insertMedium, PrioritySorted, hlt]
        | cons y ys =>
            obtain ⟨hxy, hys⟩ := h_sorted
            have ih_res := ih hys
            unfold insertMedium
            split
            · rename_i hmy
              exact ⟨hlt, ⟨hmy, hys⟩⟩
            · rename_i hnmy
              simp only [insertMedium, hnmy, ↓reduceIte] at ih_res
              exact ⟨hxy, ih_res⟩

/-! ## Additional invariants (overlapping volumes, batch events, sortedness) -/

/-- Membership in an inserted stack: the inserted medium plus the old members. -/
theorem mem_insertMedium (m x : Medium) (stack : MediumStack) :
    x ∈ insertMedium m stack ↔ x = m ∨ x ∈ stack := by
  induction stack with
  | nil => simp [insertMedium]
  | cons y ys ih =>
      unfold insertMedium
      split
      · simp
      · simp only [List.mem_cons, ih]
        constructor
        · rintro (h | h | h)
          · exact Or.inr (Or.inl h)
          · exact Or.inl h
          · exact Or.inr (Or.inr h)
        · rintro (h | h | h)
          · exact Or.inr (Or.inl h)
          · exact Or.inl h
          · exact Or.inr (Or.inr h)

/--
  Theorem 4 (`insert_comm`): for media with distinct priorities, the resulting stack does
  not depend on the order in which they were entered. Physically: the active medium inside
  overlapping volumes depends only on *which* volumes contain the ray, not on the order in
  which their boundaries were crossed. (No sortedness assumption is needed.)
-/
theorem insert_comm (stack : MediumStack) (a b : Medium)
    (h_prio : a.priority ≠ b.priority) :
    insertMedium a (insertMedium b stack) = insertMedium b (insertMedium a stack) := by
  induction stack with
  | nil =>
      simp only [insertMedium]
      by_cases hab : a.priority ≥ b.priority
      · have hba : ¬ b.priority ≥ a.priority := by omega
        simp [hab, hba]
      · have hba : b.priority ≥ a.priority := by omega
        simp [hab, hba]
  | cons x xs ih =>
      by_cases ha : a.priority ≥ x.priority <;> by_cases hb : b.priority ≥ x.priority
      · -- both go in front of x
        simp only [insertMedium, ha, hb, ↓reduceIte]
        by_cases hab : a.priority ≥ b.priority
        · have hba : ¬ b.priority ≥ a.priority := by omega
          simp [hab, hba]
        · have hba : b.priority ≥ a.priority := by omega
          simp [hab, hba]
      · -- a in front of x, b behind x
        have hba : ¬ b.priority ≥ a.priority := by omega
        simp [insertMedium, ha, hb, hba]
      · -- b in front of x, a behind x
        have hab : ¬ a.priority ≥ b.priority := by omega
        simp [insertMedium, ha, hb, hab]
      · -- both behind x
        simp [insertMedium, ha, hb, ih]

/--
  Theorem 5 (`overlapping_exit_order_invariance`): crossing two *overlapping* volumes in
  non-nested (non-LIFO) order — enter `a`, enter `b`, exit `a`, exit `b` — still restores the
  original stack exactly, provided both ids are fresh and distinct and priorities differ.
-/
theorem overlapping_exit_order_invariance (stack : MediumStack) (a b : Medium)
    (h_ab_id : a.id ≠ b.id)
    (h_fresh_a : ∀ x ∈ stack, x.id ≠ a.id)
    (h_fresh_b : ∀ x ∈ stack, x.id ≠ b.id)
    (h_prio : a.priority ≠ b.priority) :
    step (step (step (step stack (BoundaryEvent.Enter a)) (BoundaryEvent.Enter b))
      (BoundaryEvent.Exit a)) (BoundaryEvent.Exit b) = stack := by
  simp only [step]
  rw [insert_comm stack b a (Ne.symm h_prio)]
  have h_fresh_a' : ∀ x ∈ insertMedium b stack, x.id ≠ a.id := by
    intro x hx
    rcases (mem_insertMedium b x stack).mp hx with h | h
    · subst h; exact Ne.symm h_ab_id
    · exact h_fresh_a x h
  rw [remove_insert_general (insertMedium b stack) a h_fresh_a']
  exact remove_insert_general stack b h_fresh_b

/-- Helper: every element of a sorted stack has priority at most that of the head. -/
theorem sorted_le_head (x : Medium) (xs : MediumStack)
    (h_sorted : PrioritySorted (x :: xs)) :
    ∀ y ∈ xs, y.priority ≤ x.priority := by
  induction xs generalizing x with
  | nil => simp
  | cons z zs ih =>
      obtain ⟨hxz, hzs⟩ := h_sorted
      intro y hy
      rcases List.mem_cons.mp hy with h | h
      · subst h; exact hxz
      · exact Nat.le_trans (ih z hzs y h) hxz

/--
  Theorem 6 (`sorted_top_is_max`): in a priority-sorted stack the active (top) medium has
  the maximal priority among all enclosing media.
-/
theorem sorted_top_is_max (stack : MediumStack) (h_sorted : PrioritySorted stack) :
    ∀ y ∈ stack, y.priority ≤ topPriority stack := by
  cases stack with
  | nil => simp
  | cons x xs =>
      intro y hy
      rcases List.mem_cons.mp hy with h | h
      · subst h; simp [topPriority]
      · simpa [topPriority] using sorted_le_head x xs h_sorted y h

/-- Helper: a sorted stack stays sorted when its head is replaced by a higher-priority one. -/
theorem sorted_cons_of_le (x : Medium) (xs : MediumStack)
    (h_sorted : PrioritySorted xs) (h_head : ∀ y ∈ xs, y.priority ≤ x.priority) :
    PrioritySorted (x :: xs) := by
  cases xs with
  | nil => simp [PrioritySorted]
  | cons y ys => exact ⟨h_head y List.mem_cons_self, h_sorted⟩

/-- Helper: removing an element only removes members. -/
theorem mem_of_mem_removeMedium (i : Nat) (x : Medium) (stack : MediumStack)
    (h : x ∈ removeMedium i stack) : x ∈ stack := by
  induction stack with
  | nil => simp [removeMedium] at h
  | cons y ys ih =>
      unfold removeMedium at h
      split at h
      · exact List.mem_cons_of_mem y h
      · rcases List.mem_cons.mp h with h' | h'
        · subst h'; exact List.mem_cons_self
        · exact List.mem_cons_of_mem y (ih h')

/-- Helper: the tail of a sorted stack is sorted. -/
theorem sorted_tail (x : Medium) (xs : MediumStack)
    (h : PrioritySorted (x :: xs)) : PrioritySorted xs := by
  cases xs with
  | nil => simp [PrioritySorted]
  | cons y ys => exact h.2

/-- Theorem 7 (`remove_preserves_sorted`): exiting a medium preserves priority order. -/
theorem remove_preserves_sorted (stack : MediumStack) (i : Nat)
    (h_sorted : PrioritySorted stack) :
    PrioritySorted (removeMedium i stack) := by
  induction stack with
  | nil => simp [removeMedium, PrioritySorted]
  | cons x xs ih =>
      unfold removeMedium
      split
      · exact sorted_tail x xs h_sorted
      · apply sorted_cons_of_le x (removeMedium i xs) (ih (sorted_tail x xs h_sorted))
        intro y hy
        exact sorted_le_head x xs h_sorted y (mem_of_mem_removeMedium i y xs hy)

/--
  Theorem 8 (`step_preserves_sorted`): priority order is an invariant of every boundary
  event, hence (by induction) of every finite event sequence starting from vacuum.
-/
theorem step_preserves_sorted (stack : MediumStack) (e : BoundaryEvent)
    (h_sorted : PrioritySorted stack) :
    PrioritySorted (step stack e) := by
  cases e with
  | Enter m => exact insert_preserves_sorted stack m h_sorted
  | Exit m => exact remove_preserves_sorted stack m.id h_sorted

/-- Fold a list of events over a stack. -/
def run (stack : MediumStack) (events : List BoundaryEvent) : MediumStack :=
  events.foldl step stack

/-- Corollary (`run_preserves_sorted`): any event sequence from vacuum keeps the stack sorted. -/
theorem run_preserves_sorted (events : List BoundaryEvent) :
    ∀ stack, PrioritySorted stack → PrioritySorted (run stack events) := by
  induction events with
  | nil => intro stack h; simpa [run] using h
  | cons e es ih =>
      intro stack h
      simp only [run, List.foldl_cons]
      exact ih (step stack e) (step_preserves_sorted stack e h)

end VerifiedOptics

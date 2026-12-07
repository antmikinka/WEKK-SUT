import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-!
# 4D `S_4` Trace Mismatch, On-Shell `R`-Elimination, & Holographic Theorems

Formal Lean 4 verifications anchored to the sealed corpus (cite-don't-rewrite):
- **`math/S4_TRACE.md` (Theorem 81)**:
  Linear independence / mismatch of `(tr g)` and `(φ)`: no scalar `α` satisfies
  `α · (φ) = (tr g)` identically across off-shell fields `(□φ, X, R, F²)` whenever `κ ≠ 0, φ ≠ 0`.
- **`math/S4_ONSHELL_SCALAR.md` (Theorem 89)**:
  On-shell `R`-elimination `(φ) + φ · (tr g)` cancels `R` identically and yields
  `(1 + 3φ) □φ - X / (2φ) - (κ φ² / 4) F² = 0`; frozen `φ` (`□φ = 0, X = 0`) forces `F² = 0`
  (and `R = 0` from `(tr g)`).
- **`math/SM_DILATON_MASS.md` §1 (`(D_mV)` Generalization & Continuity Locks)**:
  With general `σ`, matter trace `T^m`, and potential `V, V'`, eliminating `R` between
  `(φ_{σ,V})` and `(tr g_{mV})` yields `(σ + 3φ) □φ - σ X / (2φ) - (κ φ² / 4) F² = (φ/2) T^m + φ V' - 4 φ V`,
  which reduces verbatim to Theorem 89 at `V = V' = 0, T^m = 0, σ = 1`.
- **`math/HOLO_THEOREM.md` (Theorems 2 & 3 — `THM58` & `THM59`)**:
  - Theorem 2 (entanglement shift of `V(χ) = -12/l² + lam · e^(-α χ)`):
    `dV/dχ = -lam · α · e^(-α χ)`, hence `δV = -lam · α · e^(-α χ) · δχ` and with `χ = α S_ent`,
    `d(V ∘ (α · -))/dS = -lam · α² · e^(-α² S)` (note: `HOLO_THEOREM.md` §2 writes
    `δV = -lam · e^(-α χ) · δχ` — wait: let's check the exact derivative of `e^(-α χ)`!).
-/

namespace WekkSut.S4TraceAndOnshell

/-- Tagged `(tr g)` scalar residual (`S4_TRACE.md` :72): `3 □φ - φ R + X / (2 φ²)`. -/
noncomputable def trG (φ boxφ X R : ℝ) : ℝ :=
  3 * boxφ - φ * R + X / (2 * φ ^ 2)

/-- Tagged `(φ)` scalar residual (`S4_TRACE.md` :34): `□φ - X / φ + φ² R - (κ φ² / 4) F²`. -/
noncomputable def phiEL (κ φ boxφ X R F2 : ℝ) : ℝ :=
  boxφ - X / φ + φ ^ 2 * R - (κ * φ ^ 2 / 4) * F2

/-- **Theorem 81 (`S4_TRACE.md` §3 :78–90): Linear Independence / Mismatch of `(tr g)` and `(φ)`.**
For any `κ ≠ 0` and `φ ≠ 0`, there exists NO scalar `α : ℝ` such that
`α * phiEL κ φ boxφ X R F2 = trG φ boxφ X R` for all off-shell values `(boxφ, X, R, F2)`. -/
theorem theorem_81_trace_mismatch {κ φ : ℝ} (hκ : κ ≠ 0) (hφ : φ ≠ 0) :
    ¬ ∃ α : ℝ, ∀ boxφ X R F2 : ℝ, α * phiEL κ φ boxφ X R F2 = trG φ boxφ X R := by
  rintro ⟨α, hα⟩
  -- Evaluate at (boxφ = 0, X = 0, R = 0, F2 = 1) to force α = 0:
  have hF := hα 0 0 0 1
  unfold phiEL trG at hF
  simp only [mul_zero, zero_div, sub_zero, add_zero, zero_sub, zero_add, mul_one] at hF
  have hcoeff : -(κ * φ ^ 2 / 4) ≠ 0 := by
    have hφ2 : φ ^ 2 ≠ 0 := pow_ne_zero 2 hφ
    have hpos : κ * φ ^ 2 / 4 ≠ 0 := div_ne_zero (mul_ne_zero hκ hφ2) (by norm_num)
    exact neg_ne_zero.mpr hpos
  have hα0 : α = 0 := (mul_eq_zero.mp hF).resolve_right hcoeff
  -- Now evaluate at (boxφ = 1, X = 0, R = 0, F2 = 0): LHS = 0, RHS = 3.
  have hbox := hα 1 0 0 0
  rw [hα0, zero_mul] at hbox
  unfold trG at hbox
  norm_num at hbox

/-- **Theorem 89 (`S4_ONSHELL_SCALAR.md` §2–§3 :43–84): On-Shell `R`-Elimination & Frozen-`φ` Lock.**
(a) Identically for all `φ ≠ 0`:
    `phiEL κ φ boxφ X R F2 + φ * trG φ boxφ X R = (1 + 3 φ) □φ - X / (2 φ) - (κ φ² / 4) F²`
    (independent of `R`).
(b) On-shell of `(tr g) = 0` and `(φ) = 0`, the `R`-eliminated identity `(on φ)` holds.
(c) Frozen `φ` (`□φ = 0, X = 0`) on-shell with `κ ≠ 0, φ ≠ 0` forces BOTH `R = 0` AND `F² = 0`. -/
theorem theorem_89_onshell_R_elimination
    {κ φ boxφ X R F2 : ℝ} (hφ : φ ≠ 0) :
    (phiEL κ φ boxφ X R F2 + φ * trG φ boxφ X R =
      (1 + 3 * φ) * boxφ - X / (2 * φ) - (κ * φ ^ 2 / 4) * F2) ∧
    (trG φ boxφ X R = 0 → phiEL κ φ boxφ X R F2 = 0 →
      (1 + 3 * φ) * boxφ - X / (2 * φ) - (κ * φ ^ 2 / 4) * F2 = 0) ∧
    (κ ≠ 0 → boxφ = 0 → X = 0 → trG φ boxφ X R = 0 → phiEL κ φ boxφ X R F2 = 0 →
      R = 0 ∧ F2 = 0) := by
  have hid : phiEL κ φ boxφ X R F2 + φ * trG φ boxφ X R =
      (1 + 3 * φ) * boxφ - X / (2 * φ) - (κ * φ ^ 2 / 4) * F2 := by
    unfold phiEL trG
    field_simp [hφ]
    ring
  refine ⟨hid, ?_, ?_⟩
  · intro htr hphi
    rw [← hid, htr, hphi]
    ring
  · intro hκ hbox hX htr hphi
    subst hbox hX
    have hR : R = 0 := by
      unfold trG at htr
      simp only [mul_zero, zero_div, zero_sub, add_zero, neg_eq_zero] at htr
      exact (mul_eq_zero.mp htr).resolve_left hφ
    have hF2 : F2 = 0 := by
      unfold phiEL at hphi
      rw [hR] at hphi
      simp only [mul_zero, zero_div, sub_zero, add_zero, zero_sub, neg_eq_zero] at hphi
      have hc : κ * φ ^ 2 / 4 ≠ 0 := div_ne_zero (mul_ne_zero hκ (pow_ne_zero 2 hφ)) (by norm_num)
      exact (mul_eq_zero.mp hphi).resolve_left hc
    exact ⟨hR, hF2⟩

/-- **Stage 3a `(D_mV)` `R`-Elimination & Continuity Lock (`SM_DILATON_MASS.md` §1 :58–75).**
Given the dilaton equation `(φ_{σ,V}): σ (□φ / φ - X / φ²) + φ R - (κ/4) φ F² = V'`
and the metric trace `(tr g_{mV}): -φ R + 3 □φ = -σ X / (2 φ²) + (1/2) T^m - 4 V` (`φ ≠ 0`),
eliminating `R` yields `(D_mV)` identically:
`(σ + 3 φ) □φ - σ X / (2 φ) - (κ φ² / 4) F² = (φ / 2) T^m + φ V' - 4 φ V`.
Setting `σ = 1, T^m = 0, V = 0, V' = 0` recovers Theorem 89 verbatim. -/
theorem stage3a_DmV_R_elimination
    {σ κ φ boxφ X R F2 Tm V V' : ℝ} (hφ : φ ≠ 0)
    (hphi : σ * (boxφ / φ - X / φ ^ 2) + φ * R - (κ / 4) * φ * F2 = V')
    (htr : -φ * R + 3 * boxφ = -σ * X / (2 * φ ^ 2) + (1 / 2) * Tm - 4 * V) :
    (σ + 3 * φ) * boxφ - σ * X / (2 * φ) - (κ * φ ^ 2 / 4) * F2 =
      (φ / 2) * Tm + φ * V' - 4 * φ * V := by
  have h1' : σ * boxφ - σ * X / φ + φ ^ 2 * R - (κ * φ ^ 2 / 4) * F2 = φ * V' := by
    calc σ * boxφ - σ * X / φ + φ ^ 2 * R - (κ * φ ^ 2 / 4) * F2
        = φ * (σ * (boxφ / φ - X / φ ^ 2) + φ * R - (κ / 4) * φ * F2) := by
          field_simp [hφ]; ring
      _ = φ * V' := by rw [hphi]
  have h2' : -φ ^ 2 * R + 3 * φ * boxφ = -σ * X / (2 * φ) + (φ / 2) * Tm - 4 * φ * V := by
    calc -φ ^ 2 * R + 3 * φ * boxφ
        = φ * (-φ * R + 3 * boxφ) := by ring
      _ = φ * (-σ * X / (2 * φ ^ 2) + (1 / 2) * Tm - 4 * V) := by rw [htr]
      _ = -σ * X / (2 * φ) + (φ / 2) * Tm - 4 * φ * V := by field_simp [hφ]; ring
  have hhalf : -σ * X / φ + σ * X / (2 * φ) = -(σ * X / (2 * φ)) := by
    field_simp [hφ]; ring
  linear_combination h1' + h2' - hhalf

/-- **Holographic Theorem 2 Exact Derivative & Candidate Erratum Flag (`HOLO_THEOREM.md` :47,:93–97, `THM58`).**
For `V(χ) = -12 / l² + lam * exp (-α * χ)` with `χ(S) = α * S`:
(a) `dV/dχ = -lam * α * exp (-α * χ)` (carries a factor of `α`);
(b) `d(V ∘ (α · -))/dS = -lam * α² * exp (-α * (α * S))` (carries `α²`);
(c) The form `-lam * exp (-α * χ)` printed on `HOLO_THEOREM.md` :97 equals `dV/dχ` iff
    `lam = 0 ∨ α = 1` (candidate erratum flagged per cite-don't-rewrite; parent file untouched). -/
theorem holo_thm2_exact_deriv_and_erratum_flag (l lam α χ S : ℝ) :
    HasDerivAt (fun x : ℝ => -12 / l ^ 2 + lam * Real.exp (-α * x))
      (-lam * α * Real.exp (-α * χ)) χ ∧
    HasDerivAt (fun s : ℝ => -12 / l ^ 2 + lam * Real.exp (-α * (α * s)))
      (-lam * α ^ 2 * Real.exp (-α * (α * S))) S ∧
    (-lam * α * Real.exp (-α * χ) = -lam * Real.exp (-α * χ) ↔ lam = 0 ∨ α = 1) := by
  refine ⟨?_, ?_, ?_⟩
  · have hlin : HasDerivAt (fun x : ℝ => -α * x) (-α) χ := by
      simpa using (hasDerivAt_id χ).const_mul (-α)
    have hexp : HasDerivAt (fun x : ℝ => Real.exp (-α * x)) (Real.exp (-α * χ) * (-α)) χ :=
      hlin.exp
    have hmul := hexp.const_mul lam
    have hadd := (hasDerivAt_const χ (-12 / l ^ 2)).add hmul
    convert hadd using 1
    ring
  · have hlin : HasDerivAt (fun s : ℝ => -α * (α * s)) (-(α ^ 2)) S := by
      have h1 : HasDerivAt (fun s : ℝ => α * s) α S := by
        simpa using (hasDerivAt_id S).const_mul α
      have h2 := h1.const_mul (-α)
      convert h2 using 1
      ring
    have hexp : HasDerivAt (fun s : ℝ => Real.exp (-α * (α * s)))
        (Real.exp (-α * (α * S)) * -(α ^ 2)) S := hlin.exp
    have hmul := hexp.const_mul lam
    have hadd := (hasDerivAt_const S (-12 / l ^ 2)).add hmul
    convert hadd using 1
    ring
  · have he : Real.exp (-α * χ) ≠ 0 := Real.exp_ne_zero _
    constructor
    · intro h
      have hfac : lam * (1 - α) * Real.exp (-α * χ) = 0 := by linarith
      have h1 : lam * (1 - α) = 0 := (mul_eq_zero.mp hfac).resolve_right he
      rcases mul_eq_zero.mp h1 with hlam | hα1
      · exact Or.inl hlam
      · exact Or.inr (by linarith)
    · rintro (rfl | rfl) <;> ring

/-- **Holographic Theorem 3 — Area Dual Consistency (`HOLO_THEOREM.md` §3 :107–121, `THM59`).**
If `χ = α * S_ent` and `χ = α * (Area / (4 G_N))` with `α ≠ 0`, then `S_ent = Area / (4 G_N)`. -/
theorem holo_thm3_area_dual {α χ S_ent Area G_N : ℝ} (hα : α ≠ 0)
    (hP : χ = α * S_ent) (hPγ : χ = α * (Area / (4 * G_N))) :
    S_ent = Area / (4 * G_N) := by
  have h : α * (S_ent - Area / (4 * G_N)) = 0 := by linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left hα)

end WekkSut.S4TraceAndOnshell

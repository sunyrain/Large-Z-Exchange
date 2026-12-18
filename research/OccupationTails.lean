import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Algebra for Occupation-Tails.tex. The trace lives on the finite middle block.
   The Coulomb integral, the occupation tail and the atomic estimates are outside
   these statements. -/
namespace OccupationTails

/-- The quarter identity in a possibly noncommutative ring, with B = P * P.
    On the middle subspace G is the identity. Only additivity and cyclicity
    of the trace enter. -/
theorem quarter_identity {R : Type*} [Ring R] (tr : R →+ ℝ)
    (cyclic : ∀ x y : R, tr (x*y) = tr (y*x)) (P γ : R) :
    let B := P*P
    let C := P*γ*P
    4*tr (B*γ*B*(1-γ)) = tr (B*B) - tr ((B-C-C)*(B-C-C)) := by
  let B := P*P
  let C := P*γ*P
  have key : tr (B*γ*B*(1-γ)) = tr (C*B) - tr (C*C) := by
    calc
      _ = tr (P*(P*γ*B*(1-γ))) := by congr 1; unfold B; noncomm_ring
      _ = tr ((P*γ*B*(1-γ))*P) := cyclic _ _
      _ = tr (C*B-C*C) := by congr 1; unfold C B; noncomm_ring
      _ = _ := map_sub _ _ _
  change 4*tr (B*γ*B*(1-γ)) = tr (B*B) - tr ((B-C-C)*(B-C-C))
  rw [key]
  simp only [sub_mul, mul_sub, map_sub, cyclic B C]
  ring

/-- Positivity of the trace of the self-adjoint square is an explicit input. -/
theorem quarter_bound {R : Type*} [Ring R] (tr : R →+ ℝ)
    (cyclic : ∀ x y : R, tr (x*y) = tr (y*x)) (P γ : R)
    (pos : let D := P*P-P*γ*P-P*γ*P; 0 ≤ tr (D*D)) :
    tr ((P*P)*γ*(P*P)*(1-γ)) ≤ tr ((P*P)*(P*P))/4 := by
  have h := quarter_identity tr cyclic P γ
  dsimp only at h pos
  linarith

/-- Algebraic form of the small-tail radial integral. For t = r^2 at the
    splitting radius, a = r^3 v with v the square root of the local bound. -/
theorem radial_split {r v a : ℝ} (hr : 0 < r) (ha : a = r^3*v) :
    (2*r*v + a/r^2)^3 = 27*a*v^2 := by
  rw [ha]
  field_simp
  ring

/-- A double flip has a uniform negative expectation. Here s = sqrt eta,
    t = sqrt (1-eta), h = sqrt (binom z 2), and z is the particle number. -/
theorem double_flip {s t h z : ℝ} (hs : 0 ≤ s) (hs' : s ≤ 1/10)
    (ht : 0 ≤ t) (hn : s^2+t^2 = 1) (hz : 2 ≤ z)
    (hh : 0 < h) (hb : h^2 = z*(z-1)/2) :
    -2*s*t/h + 2*(z-2)*s^2/h^2 ≤ -s/z := by
  have hz' : 0 < z := by linarith
  have ht' : 9/10 ≤ t := by nlinarith
  have hh' : h ≤ z := by nlinarith [sq_nonneg z]
  have h₁ : s*t/h ≥ s*t/z := by
    exact div_le_div_of_nonneg_left (mul_nonneg hs ht) hh hh'
  have h₂ : 2*(z-2)*s^2/h^2 ≤ 4*s^2/z := by
    rw [div_le_div_iff₀ (by positivity) hz']
    rw [hb]
    nlinarith [mul_nonneg hz'.le (sq_nonneg s)]
  have h₃ : (-2*(s*t)+4*s^2)/z ≤ -s/z := by
    apply div_le_div_of_nonneg_right _ hz'.le
    nlinarith [mul_le_mul_of_nonneg_left ht' hs, mul_le_mul_of_nonneg_left hs' hs]
  linarith [show (-2*(s*t)+4*s^2)/z = -2*(s*t/z)+4*s^2/z by ring,
    show -2*s*t/h = -2*(s*t/h) by ring]

/-- The same distinct-cell lower bound after summing all unordered pairs. -/
theorem pair_gain {z s R : ℝ} (hz : 2 ≤ z) (hs : 0 ≤ s) (hR : 0 < R) :
    3*z*s/(64*R) ≤ z*(z-1)/2 * (3/(16*R)) * (s/z) := by
  have hz' : 0 < z := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right hz hs]

/-- Select the one-body matrix at the second minimization. For a projection
    the fixed-matrix deficit can be zero with a positive selection error. -/
theorem selection {U X Wγ Wmin v : ℝ} (h : Wmin ≤ Wγ - v) :
    (U - X - Wγ) + v ≤ (U - Wmin) - X := by
  linarith

/-- Bound on a matched pair with grid spacing l. -/
theorem matching {a b c d l : ℝ} (hl : 0 < l)
    (ha : 1/(2*l) ≤ a) (hb : 1/(2*l) ≤ b)
    (hc : c ≤ 1/(8*l)) (hd : d ≤ 1/(8*l)) :
    3/(16*l) ≤ (a+b-c-d)/4 := by
  have h : (1/(2*l)+1/(2*l)-1/(8*l)-1/(8*l))/4 = 3/(16*l) := by
    field_simp
    ring
  linarith

/-- The spin-averaged one-particle-per-ball test attains the middle bound. -/
theorem sharp_middle {U X W cross self I : ℝ}
    (hu : U = cross + self/2) (hi : I = 2*self) (hx : X = I/8)
    (htrial : W ≤ cross) (hupper : U-X-W ≤ I/8) :
    W = cross ∧ U-X-W = I/8 := by
  constructor <;> linarith

end OccupationTails
#print axioms OccupationTails.quarter_identity
#print axioms OccupationTails.quarter_bound
#print axioms OccupationTails.radial_split
#print axioms OccupationTails.double_flip
#print axioms OccupationTails.pair_gain
#print axioms OccupationTails.selection
#print axioms OccupationTails.matching
#print axioms OccupationTails.sharp_middle

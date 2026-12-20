import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Algebra and deterministic inequalities in Sharp-Exchange.tex.
The spectral, many-electron and uniform analytic inputs remain hypotheses. -/

noncomputable section
namespace SharpExchange
open Finset

/-- The commutator entering the first spatial moment of a divided test. -/
theorem spatial_moment {A : Type*} [Ring A] (P T X : A) :
    X*(P*T-T*P)-(P*T-T*P)*X =
      (X*P-P*X)*T-T*(X*P-P*X) + (P*(X*T-T*X)-(X*T-T*X)*P) := by
  noncomm_ring

/-- The same-index term in the Fourier commutator has to be removed
before using a particle or hole bound. -/
theorem remove_self {ι A : Type*} [DecidableEq ι] [Ring A]
    (s : Finset ι) (m b : ι → A) :
    (∑ i ∈ s, m i) * (∑ j ∈ s, b j) - (∑ i ∈ s, m i*b i) =
      ∑ i ∈ s, ∑ j ∈ s.erase i, m i*b j := by
  rw [sum_mul, ← sum_sub_distrib]
  apply sum_congr rfl
  intro i hi
  rw [mul_sum]
  exact (eq_sub_of_add_eq (sum_erase_add _ _ hi)).symm

/-- A finite version of spectral separation with both orientations. -/
theorem spectral_gap {ι : Type*} (s : Finset ι) (x y a : ι → ℝ) (d : ℝ)
    (gap : ∀ i ∈ s, d^2 ≤ (x i - y i)^2) :
    d^2 * (∑ i ∈ s, (a i)^2) ≤ ∑ i ∈ s, ((x i-y i)*a i)^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_pow]
  exact mul_le_mul_of_nonneg_right (gap i hi) (sq_nonneg _)

/-- The truncated ball variance is bounded by the reference variance
and twice the integrated positive deficit. -/
theorem variance_budget {ι : Type*} (s : Finset ι)
    (v v₀ : ι → ℝ) (E : ℝ)
    (hl : -E ≤ ∑ i ∈ s, (v₀ i-v i))
    (hp : ∑ i ∈ s, max (v₀ i-v i) 0 ≤ E) :
    (∑ i ∈ s, |v₀ i-v i|) ≤ 3*E := by
  have aux : (∑ i ∈ s, |v₀ i-v i|) =
      (∑ i ∈ s, (2*max (v₀ i-v i) 0-(v₀ i-v i))) := by
    apply sum_congr rfl
    intro i _
    rcases le_total (v₀ i-v i) 0 with hn | hn
    · rw [abs_of_nonpos hn,max_eq_right hn]
      ring
    rw [abs_of_nonneg hn,max_eq_left hn]
    ring
  rw [aux, sum_sub_distrib, ← mul_sum]
  linarith

/-- The two scale regimes after applying the first moment of the test.
The squared loss from the band is at most 2 λ². -/
theorem two_scales {d r l : ℝ} (hd : 0 < d) (hr : 0 < r) (hl : 0 < l) :
    (min 1 (l / (d*r)))^2 * r^2 * d * (d + l/r) ≤ 2*l^2 := by
  rcases le_total (d*r) l with h | h
  · rw [min_eq_left ((one_le_div (by positivity)).mpr h)]
    have h₁ := mul_le_mul_of_nonneg_right h (show 0 ≤ d*r by positivity)
    have h₂ := mul_le_mul_of_nonneg_left h hl.le
    have he : (1 : ℝ)^2 * r^2 * d * (d+l/r) = d*r*(d*r)+l*(d*r) := by
      field_simp
    rw [he]
    linarith
  rw [min_eq_right ((div_le_one (by positivity)).mpr h)]
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg l)]

/-- Cancellation of the frozen exchange commutator under the
reflection that interchanges the two projection factors. -/
theorem frozen {ι : Type*} [Fintype ι] (e : ι ≃ ι) (f : ι → ℝ)
    (h : ∀ i, f (e i) = - f i) : ∑ i, f i = 0 := by
  have aux := Equiv.sum_comp e f
  simp_rw [h] at aux
  rw [sum_neg_distrib] at aux
  linarith

/-- The radial comparison in the variable x = (z / ρ*)^(3/2).
This controls distance from the unique maximum without derivatives. -/
theorem profile_gap {x : ℝ} (hx : 0 < x) :
    (Real.sqrt x-1)^2 ≤ x-1-Real.log x := by
  have hp := Real.sqrt_pos.mpr hx
  have h := Real.log_le_sub_one_of_pos hp
  have hl := Real.log_pow (Real.sqrt x) 2
  rw [Real.sq_sqrt hx.le, Nat.cast_ofNat] at hl
  nlinarith [Real.sq_sqrt hx.le]

/-- A uniform error and optimality imply a squared distance bound. -/
theorem optimum {x e c a b : ℝ} (hx : 0 < x) (hc : 0 < c)
    (ha : a ≤ c*(Real.log x-x+1)+e) (hb : -e ≤ b) (hm : b ≤ a) :
    c*(Real.sqrt x-1)^2 ≤ 2*e := by
  linarith [mul_le_mul_of_nonneg_left (profile_gap hx) hc.le]

end SharpExchange
#print axioms SharpExchange.spatial_moment
#print axioms SharpExchange.remove_self
#print axioms SharpExchange.spectral_gap
#print axioms SharpExchange.variance_budget
#print axioms SharpExchange.two_scales
#print axioms SharpExchange.frozen
#print axioms SharpExchange.profile_gap
#print axioms SharpExchange.optimum

import Mathlib.Data.Real.Basic
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Algebraic checks for Matched-Transition.tex. The atom, compact
operators, kinetic regularity and asymptotic error estimates are not
formalized in this supplement. -/
namespace MatchedTransition

open Finset

theorem singular_error_rank (n : ℕ) (hn : n ≥ 1) :
    (n+n-1)+n-1 ≤ 3*n ∧ 1 ≤ (n+n-1)+n-1 := by omega

theorem translation_scale :
    (5/2 : ℝ)/3+1/2 = 4/3 ∧ (3 : ℝ)/3+1/2 = 3/2 := by norm_num

theorem count_cutoff :
    (8/3 : ℝ)-10*(3/2) < -10 ∧ (-10 : ℝ)+8/3 < -1 := by norm_num

theorem residual_gram {A : Type*} [Ring A] (x y a b : A) :
    x*y-a*b = x*(y-b)+(x-a)*b := by noncomm_ring

theorem projection_gram {A : Type*} [Ring A] (x p y : A)
    (hp : p*p = p) :
    x*(1-p)*((1-p)*y) = x*y-(x*p)*(p*y) := by
  calc
    _ = x*((1-p)*(1-p))*y := by noncomm_ring
    _ = x*(1-p-p+p*p)*y := by noncomm_ring
    _ = _ := by rw [hp, mul_assoc x p (p*y), ← mul_assoc p p y, hp]; noncomm_ring

theorem low_energy_split {A : Type*} [Ring A] (u a b : A) :
    u*(1-a)+u*(a-b)+u*b = u := by noncomm_ring

theorem best_weighted_bound {ι : Type*} (s : Finset ι)
    (f v : ι → ℝ) (B : ℝ) (h : s.Nonempty)
    (hv : ∀ i ∈ s, 0 < v i)
    (hb : (∑ i ∈ s, v i*f i) ≤ B*(∑ i ∈ s, v i)) :
    ∃ i ∈ s, f i ≤ B := by
  by_contra! bad
  have hlt : (∑ i ∈ s, B*v i) < ∑ i ∈ s, v i*f i := by
    apply Finset.sum_lt_sum_of_nonempty h
    intro i hi
    rw [mul_comm B]
    exact mul_lt_mul_of_pos_left (bad i hi) (hv i hi)
  rw [← Finset.mul_sum] at hlt
  exact (not_lt_of_ge hb) hlt

theorem volume_ratio (a b c : ℝ) (ha : a ≠ 0) :
    a*(c-b^2/a) = a*c-b^2 := by field_simp

theorem inserted_count (k : ℕ) :
    (∑ _i ∈ range (k+1), (1 : ℕ)) = k+1 := by simp

theorem bridge_split {A : Type*} [Ring A] (a b c d : A) :
    a-d = (a-b)+(b-c)+(c-d) := by abel

theorem angle_norm (n e : ℝ) :
    n+n-2*e = 2*(n-e) := by ring

theorem angular_symbol (x y z a b c : ℝ) :
    (x*b-y*a)^2+(x*c-z*a)^2+(y*c-z*b)^2 =
    (x^2+y^2+z^2)*(a^2+b^2+c^2)-(x*a+y*b+z*c)^2 := by ring

theorem angular_domination (r s c : ℝ) (h : s ≤ r) :
    s-c ≤ r-c := sub_le_sub_right h c

theorem polynomial_root_upper (n : ℝ) :
    n*(n+3) ≤ (n+2)^2 ∨ n < 0 := by
  rcases le_or_gt 0 n with h|h
  · left; nlinarith
  · exact Or.inr h

theorem spectral_separation (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x-y)^2 ≤ |x^2-y^2| := by
  rcases le_total x y with h|h
  · rw [abs_of_nonpos (by nlinarith : x^2-y^2 ≤ 0)]
    nlinarith
  · rw [abs_of_nonneg (by nlinarith : 0 ≤ x^2-y^2)]
    nlinarith

theorem packet_order : (-1/2 : ℝ)+3/16 < 0 := by norm_num

theorem radial_slope (x y a b : ℝ) (h : b-a ≤ (y-x)/2) :
    (y-b)-(x-a) ≥ (y-x)/2 := by linarith

theorem angular_area (p : ℝ) :
    4*p*(2*p)*p = 8*p^3 := by ring

theorem angular_normalization (p h : ℝ) (hp : p ≠ 0) :
    8*p^3*h/(4*p^3)=2*h := by field_simp; ring

theorem radial_expansion (a t : ℝ) :
    (1+a*t/2)^3 = 1+3*a*t/2+3*a^2*t^2/4+a^3*t^3/8 := by ring

theorem weighted_correction (p d a : ℝ) (hp : p ≠ 0) :
    d/(2*p)^3*(a/2) = d/4*(a/(4*p^3)) := by field_simp; ring

theorem threshold_slope (t : ℝ) (ht : t ≠ 0) :
    1/(4*t)*(3/4) = 3/(16*t) := by field_simp; ring

theorem inverse_correction (a b l : ℝ) (hb : b ≠ 0) (hl : l ≠ 0) :
    b*(-3*a/(2*l*b))+3*a/(2*l) = 0 := by field_simp; ring

theorem edge_correction (p r b h : ℝ) (hp : p ≠ 0) (hr : r ≠ 0) :
    (48*p*r^3*(2*b-h))/(6*32*p*r^3)+h/4 = 2*b/4 := by
  field_simp
  ring

theorem critical_bracket (a b x : ℝ) (ha : 0 < a) (h : x < b) :
    x/a < b/a := (div_lt_div_iff_of_pos_right ha).mpr h

end MatchedTransition
#print axioms MatchedTransition.singular_error_rank
#print axioms MatchedTransition.translation_scale
#print axioms MatchedTransition.count_cutoff
#print axioms MatchedTransition.residual_gram
#print axioms MatchedTransition.projection_gram
#print axioms MatchedTransition.low_energy_split
#print axioms MatchedTransition.best_weighted_bound
#print axioms MatchedTransition.volume_ratio
#print axioms MatchedTransition.inserted_count
#print axioms MatchedTransition.bridge_split
#print axioms MatchedTransition.angle_norm
#print axioms MatchedTransition.angular_symbol
#print axioms MatchedTransition.angular_domination
#print axioms MatchedTransition.polynomial_root_upper
#print axioms MatchedTransition.spectral_separation
#print axioms MatchedTransition.packet_order
#print axioms MatchedTransition.radial_slope
#print axioms MatchedTransition.angular_area
#print axioms MatchedTransition.angular_normalization
#print axioms MatchedTransition.radial_expansion
#print axioms MatchedTransition.weighted_correction
#print axioms MatchedTransition.threshold_slope
#print axioms MatchedTransition.inverse_correction
#print axioms MatchedTransition.edge_correction
#print axioms MatchedTransition.critical_bracket

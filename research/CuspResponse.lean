import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite algebra in Cusp-Response.tex. These checks do not establish the
analytic input, the trace-class expansion or its application to atoms. -/

namespace CuspResponse

theorem radial_step (k l : ℝ) (hk : 1 ≤ k) (hl : 0 ≤ l) :
    2 * (l + 1) / 3 + (k - 1) / 9 ≤ k + 2 * l + 1 := by
  linarith

theorem s_series_two (E : ℝ) :
    2 * 3 * ((1-E)/3) = -2 * (-1) - 2 * E := by ring

theorem s_series_three (E : ℝ) :
    3 * 4 * ((-1+4*E)/18) = -2 * ((1-E)/3) - 2 * E * (-1) := by ring

theorem s_series_four (E : ℝ) :
    4 * 5 * ((1-10*E+6*E^2)/180) = -2 * ((-1+4*E)/18) - 2 * E * ((1-E)/3) := by
  ring

noncomputable def second (E : ℝ) := (1-E)/3

noncomputable def fourth (E : ℝ) := (1-10*E+6*E^2)/180

theorem radial_determinant (x y z : ℝ) :
    (second y - second x) * (fourth z - fourth x) -
    (second z - second x) * (fourth y - fourth x) =
    -(y-x)*(z-x)*(z-y)/90 := by
  unfold second fourth
  ring

theorem radial_invertible (x y z : ℝ) (h : y ≠ x) (k : z ≠ x) (l : z ≠ y) :
    (second y - second x) * (fourth z - fourth x) -
    (second z - second x) * (fourth y - fourth x) ≠ 0 := by
  rw [radial_determinant]
  exact div_ne_zero (mul_ne_zero (mul_ne_zero (neg_ne_zero.mpr (sub_ne_zero.mpr h))
    (sub_ne_zero.mpr k)) (sub_ne_zero.mpr l)) (by norm_num)

theorem cubic_affine (E : ℝ) :
    (-1+4*E)/18 = 1/6 - 2/3 * second E := by
  unfold second
  ring

theorem angular_integral_low (r t : ℝ) :
    (r+t)^3-(r-t)^3 = 6*r^2*t+2*t^3 := by ring

theorem angular_integral_high (r t : ℝ) :
    (r+t)^3-(t-r)^3 = 6*t^2*r+2*r^3 := by ring

theorem radial_marginal (r : ℝ) :
    r^4+r^4/5+3*(1-r^4)/4+r^2*(1-r^2)/2 = 3/4+r^2/2-r^4/20 := by
  ring

theorem distance_mean :
    (3/4 : ℝ) + 3/5/2 - 3/7/20 = 36/35 := by norm_num

theorem distance_variance :
    (6/5 : ℝ) - (36/35)^2 = 174/1225 := by norm_num

theorem marginal_variance :
    (3/4 : ℝ)^2 + 3/4 * (3/5) + (1/4-3/40) * (3/7)
      - (1/20) * (3/9) + (1/400) * (3/11) - (36/35)^2 = 548/40425 := by
  norm_num

theorem residual_variance :
    (174/1225 : ℝ) - 2 * (548/40425) = 4646/40425 := by norm_num

/-- Formal square completion. The row and column variables are distinct. -/
theorem schur_completion {A : Type*} [Ring A] (x y z t d i u v b : A)
    (h : d*i = 1) (k : i*d = 1) :
    -(x*d*y) + x*v*t + z*u*y + z*b*t =
    -((x-z*u*i)*d*(y-i*v*t)) + z*(b+u*i*v)*t := by
  have hd : (x-z*u*i)*d = x*d-z*u := by
    rw [sub_mul, mul_assoc (z*u) i d, k, mul_one]
  rw [hd]
  have hh : x*d*(i*v*t) = x*v*t := by
    rw [← mul_assoc, ← mul_assoc, mul_assoc x d i, h, mul_one]
  rw [sub_mul, mul_sub, hh]
  noncomm_ring

theorem schur_radial (a b r s p q : ℝ) (ha : a ≠ 0) :
    -a*r*s - b*(r*q+p*s) + (a*r+b*p)*(a*s+b*q)/a = b^2/a*p*q := by
  field_simp
  ring

theorem trace_cancellation (s p n : ℝ) :
    (-s+(-s+2*p)) - ((-s)+(-2*s+2*n)+(-s+2*p))/2 = p-n := by ring

theorem angular_contraction (s t : ℝ) :
    3*max s 0 + 9*max t 0 - 6*max ((s+3*t)/2) 0 =
      3*(max s 0+3*max t 0-max (s+3*t) 0) := by
  rcases le_total 0 (s+3*t) with h | h
  · rw [max_eq_left h, max_eq_left (by linarith : 0 ≤ (s+3*t)/2)]
    ring
  · rw [max_eq_right h, max_eq_right (by linarith : (s+3*t)/2 ≤ 0)]
    ring

theorem angular_nonnegative (s t : ℝ) :
    0 ≤ 3*(max s 0+3*max t 0-max (s+3*t) 0) := by
  have h : max (s+3*t) 0 ≤ max s 0+3*max t 0 := by
    apply max_le
    · linarith [le_max_left s (0 : ℝ), le_max_left t (0 : ℝ)]
    · linarith [le_max_right s (0 : ℝ), le_max_right t (0 : ℝ)]
  linarith

theorem ratio_division (d m : ℝ) (hm : m ≠ 0) :
    d/m - 1/2 = (d-m/2)/m := by
  field_simp

theorem quadratic_lower (a w s t : ℝ) (ha : 0 < a) :
    w^4/(16*a^2)*(4646/40425) ≤
      ((w^2/2)^2/a*(4646/40425) + 3*(max s 0+3*max t 0-max (s+3*t) 0))/(4*a) := by
  have h : (0 : ℝ) < 4*a := by linarith
  have hm : w^4/(16*a^2)*(4646/40425)*(4*a) = (w^2/2)^2/a*(4646/40425) := by
    field_simp
    ring
  rw [le_div_iff₀ h, hm]
  exact le_add_of_nonneg_right (angular_nonnegative s t)

theorem quadratic_positive (a w : ℝ) (ha : 0 < a) (hw : 0 < w) :
    0 < w^4/(16*a^2)*(4646/40425) := by
  exact mul_pos (div_pos (pow_pos hw _) (mul_pos (by norm_num) (pow_pos ha _)))
    (by norm_num)

theorem constraint_power (r z : ℝ) (hr : 0 < r) (hz : 0 < z) :
    (r^3)^2/z * r^2 * (r^11)⁻¹ = 1/(z*r^3) := by
  field_simp

/-- Here e = Z^(-1/12) and t = R in the larger-radius regime. -/
theorem feasibility_threshold (t e : ℝ) (he : 0 < e) (h : e ≤ t) :
    e^4/t^2 ≤ e^2 := by
  have ht : 0 < t := lt_of_lt_of_le he h
  rw [div_le_iff₀ (pow_pos ht 2)]
  have h₂ : e^2 ≤ t^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h₂ (sq_nonneg e)]

theorem feasible_loss (t e : ℝ) (he : 0 < e) (h : e ≤ t) :
    e^12/t^3 ≤ e^9 := by
  have ht : 0 < t := lt_of_lt_of_le he h
  rw [div_le_iff₀ (pow_pos ht 3)]
  have h₃ : e^3 ≤ t^3 := by
    have h₂ : e^2 ≤ t^2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg e),
      mul_le_mul_of_nonneg_right h₂ ht.le]
  nlinarith [mul_le_mul_of_nonneg_left h₃ (pow_pos he 9).le]

end CuspResponse

#print axioms CuspResponse.radial_step
#print axioms CuspResponse.s_series_two
#print axioms CuspResponse.s_series_three
#print axioms CuspResponse.s_series_four
#print axioms CuspResponse.radial_determinant
#print axioms CuspResponse.radial_invertible
#print axioms CuspResponse.cubic_affine
#print axioms CuspResponse.angular_integral_low
#print axioms CuspResponse.angular_integral_high
#print axioms CuspResponse.radial_marginal
#print axioms CuspResponse.distance_mean
#print axioms CuspResponse.distance_variance
#print axioms CuspResponse.marginal_variance
#print axioms CuspResponse.residual_variance
#print axioms CuspResponse.schur_completion
#print axioms CuspResponse.schur_radial
#print axioms CuspResponse.trace_cancellation
#print axioms CuspResponse.angular_contraction
#print axioms CuspResponse.angular_nonnegative
#print axioms CuspResponse.ratio_division
#print axioms CuspResponse.quadratic_lower
#print axioms CuspResponse.quadratic_positive
#print axioms CuspResponse.constraint_power
#print axioms CuspResponse.feasibility_threshold
#print axioms CuspResponse.feasible_loss

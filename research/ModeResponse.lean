import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Algebra from Mode-Response.tex. No claim of a formalization of the
analytic regularity, the CAR representation, or the spectral bounds. -/

namespace ModeResponse

/-- The mixed contribution on a two by two exterior minor. -/
theorem mixed_minor (u v w t x y p q : ℝ) :
    (u*x)*(t*q) + (w*p)*(v*y) - (u*y)*(t*p) - (w*q)*(v*x) =
    (u*t-v*w)*(x*q-y*p) := by
  ring

/-- Multiplying on both sides by the inverse dressing factors. -/
theorem inverse_columns {A : Type*} [Ring A] (r u x : A) (h : r*u = 1) (k : u*r = 1) :
    r*(u*x*u)*r = x := by
  rw [← mul_assoc, ← mul_assoc, h, one_mul, mul_assoc, k, mul_one]

theorem resolvent_variation {A : Type*} [Ring A] (c d r s : A)
    (hr : r*(1-c) = 1) (hs : (1-d)*s = 1) :
    s-r = r*(d-c)*s := by
  calc
    s-r = r*(1-c)*s - r*((1-d)*s) := by rw [hr, hs, one_mul, mul_one]
    _ = _ := by noncomm_ring

theorem double_derivative {A : Type*} [Ring A] (r x y : A) :
    (r*x*r)*y*r + r*y*(r*x*r) = r*(x*r*y+y*r*x)*r := by
  noncomm_ring

/-- Number compression kills the off-diagonal terms. -/
theorem complementary_blocks {A : Type*} [Ring A] (p x : A) :
    p*x*p + p*x*(1-p) + (1-p)*x*p + (1-p)*x*(1-p) = x := by
  noncomm_ring

theorem projected_support {A : Type*} [Ring A] (e t p : A)
    (h : e*p = 0) (k : p*e = 0) :
    e*(t*p+p*t)*e = 0 := by
  rw [mul_add, add_mul, mul_assoc e (t*p) e, mul_assoc t p e, k,
    mul_zero, mul_zero, ← mul_assoc e p t, h, zero_mul, zero_mul, add_zero]

/-- The commutator disappears after taking the trace. -/
theorem trace_square_difference {A : Type*} [Ring A] (y a : A) :
    (y-a)*(y+a) - (y*a-a*y) = y*y-a*a := by
  noncomm_ring

theorem trace_deficit (x y a b m d r : ℝ)
    (hm : 0 < m) (hy : y ≤ x) (hb : b ≤ 2*m*(y-a)) (hr : r ≤ a+d) :
    b/(2*m) - d ≤ x-r := by
  have h : (0 : ℝ) < 2*m := by linarith
  have hv : b/(2*m) ≤ y-a := (div_le_iff₀ h).mpr (by linarith)
  linarith

theorem test_rank (n m : ℕ) (h : 4*n ≤ m) : m ≤ 2*(m-2*n) := by omega

theorem mode_rank_cost (n : ℕ) : 4+2*n ≤ 4*(1+n) := by omega

theorem spectral_error (b c t d : ℝ)
    (ht : 0 < t) (hd : 0 ≤ d) (hc : t ≤ c) (hb : b ≤ d*t) :
    b/c ≤ d := by
  rw [div_le_iff₀ (lt_of_lt_of_le ht hc)]
  exact hb.trans (mul_le_mul_of_nonneg_left hc hd)

theorem weighted_extension {A : Type*} [Ring A] (p h x : A) :
    (p+h)*x*(p+h) - p*x*p = h*x*p + p*x*h + h*x*h := by
  noncomm_ring

theorem schur_lift {A : Type*} [Ring A] (g u v b c d : A) :
    g + v*(b-c+d)*u = (g-v*(c-d)*u)+v*b*u := by
  noncomm_ring

theorem scalar_schur (a b c x y : ℝ) (ha : a ≠ 0) :
    a*x^2+2*b*x*y+c*y^2 - a*(x+(b/a)*y)^2 = (c-b^2/a)*y^2 := by
  field_simp
  ring

theorem small_slice (z k d : ℝ) (hz : z ≠ 0) (hk : k ≠ 0) :
    z*k*(d/(z*k)) = d := by
  field_simp

theorem lift_size (d m : ℝ) (hd : 0 ≤ d) (hd' : d ≤ 1) (hm : 0 ≤ m) :
    (2*d+d^2)*m+(1+d)^2*d ≤ (3*m+4)*d := by
  have h : d^2 ≤ d := by nlinarith
  have hj : (1+d)^2 ≤ (4 : ℝ) := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right h hm, mul_le_mul_of_nonneg_right hj hd]

theorem fourier_rate (x : ℝ) (hx : x ≠ 0) :
    (x^4)⁻¹ / x = (x^5)⁻¹ := by
  field_simp

theorem test_scaling (h : ℝ) (hh : h ≠ 0) :
    (h^4)^2 / h^3 = h^5 := by
  field_simp

theorem lower_remainder (c h : ℝ) (hh : 0 ≤ h) (hsmall : 4*h ≤ c^2) :
    4*h^6 ≤ c^2*h^5 := by
  nlinarith [mul_le_mul_of_nonneg_right hsmall (pow_nonneg hh 5)]

theorem finite_charge_threshold (β : ℝ) (hb : β < 1/5) :
    5/6*β < 1/6 := by linarith

theorem finite_loss_threshold (β : ℝ) (hb : β < 1/10) :
    5/3*β < 1/6 := by linarith

theorem slice_budget (u : ℝ) (hu : u ≠ 0) :
    u^6/(u^5)⁻¹ = u^11 := by
  field_simp

end ModeResponse
#print axioms ModeResponse.mixed_minor
#print axioms ModeResponse.inverse_columns
#print axioms ModeResponse.resolvent_variation
#print axioms ModeResponse.double_derivative
#print axioms ModeResponse.complementary_blocks
#print axioms ModeResponse.projected_support
#print axioms ModeResponse.trace_square_difference
#print axioms ModeResponse.trace_deficit
#print axioms ModeResponse.test_rank
#print axioms ModeResponse.mode_rank_cost
#print axioms ModeResponse.spectral_error
#print axioms ModeResponse.weighted_extension
#print axioms ModeResponse.schur_lift
#print axioms ModeResponse.scalar_schur
#print axioms ModeResponse.small_slice
#print axioms ModeResponse.lift_size
#print axioms ModeResponse.fourier_rate
#print axioms ModeResponse.test_scaling
#print axioms ModeResponse.lower_remainder
#print axioms ModeResponse.finite_charge_threshold
#print axioms ModeResponse.finite_loss_threshold
#print axioms ModeResponse.slice_budget

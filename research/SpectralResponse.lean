import Mathlib.Data.Real.Basic
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite identities for Spectral-Response.tex. No formal proof of the
spectral theorem, estimates on differential equations or atomic inputs. -/
namespace SpectralResponse

open Finset

theorem angular_step (w : ℕ) :
    (w+1)*(w+2) + 2*(2*(w+2)+1) = (w+3)*(w+4) := by ring

theorem angular_even (k : ℕ) :
    (∑ i ∈ range (k+1), 2*(2*(2*i)+1)) = (2*k+1)*(2*k+2) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [sum_range_succ, ih]
    ring

theorem angular_odd (k : ℕ) :
    (∑ i ∈ range (k+1), 2*(2*(2*i+1)+1)) = (2*k+2)*(2*k+3) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [sum_range_succ, ih]
    ring

theorem cumulative_count (k : ℕ) :
    3*(∑ i ∈ range (k+1), (i+1)*(i+2)) = (k+1)*(k+2)*(k+3) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [sum_range_succ, mul_add, ih]
    ring

theorem degree_index (l k : ℕ) (hk : 1 ≤ k) :
    l+k ≤ l+2*(k-1)+1 ∧ l+2*(k-1)+1 ≤ 2*(l+k) := by omega

theorem normalization_step (l n : ℝ) (hl : 0 < l) (hn : 0 < n) :
    4*(1-l^2/n^2)/((2*l)^2*(2*l+1)^2) =
    (1/l^2-1/n^2)/(2*l+1)^2 := by
  have hh : 0 < 2*l+1 := by linarith
  field_simp
  ring

theorem energy_gap (x y : ℝ) (hx : 0 < x) (hxy : x ≤ y) :
    (y-x)/y^3 ≤ 1/(2*x^2) - 1/(2*y^2) := by
  have hy := lt_of_lt_of_le hx hxy
  have he : 1/(2*x^2) - 1/(2*y^2) - (y-x)/y^3 =
      (y-x)^2*(y+2*x)/(2*x^2*y^3) := by
    field_simp
    ring
  have h1 : 0 ≤ (y-x)^2*(y+2*x) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  have h2 : 0 < 2*x^2*y^3 := mul_pos (mul_pos (by norm_num) (pow_pos hx 2)) (pow_pos hy 3)
  exact sub_nonneg.mp (he.symm ▸ div_nonneg h1 h2.le : 0 ≤
    1/(2*x^2) - 1/(2*y^2) - (y-x)/y^3)

theorem taylor_moment (j l a b c e : ℝ)
    (h : (j+2)*(j+2*l+3)*c = -2*b-2*e*a) :
    -b - (j+2)*(j+2*l+3)*c/2 = e*a := by
  rw [h]
  ring

theorem channel_exponent (l k : ℕ) :
    2*(2*l+2*k+2*k) = 4*(l+2*k) := by ring

theorem interpolation_scale (j l m : ℝ) (hj : 1 ≤ j) (hl : 0 ≤ l) (hm : 1 ≤ m) :
    2/(6*m)+8*(j-1)/36 ≤ j+2*l+1 := by
  have ha : 0 < 6*m := by linarith
  have h : 2/(6*m) ≤ 1 := (div_le_iff₀ ha).mpr (by linarith)
  linarith

theorem radial_barrier (a m r z : ℝ)
    (ha : 1 ≤ a) (hm : 2 ≤ m) (hr : 0 < r) (hr' : 4*m*r ≤ a) (hz : z ≤ m^2) :
    4*m^2 + 2*z - (4*a*m-2)/r ≤ 0 := by
  rw [sub_nonpos, le_div_iff₀ hr]
  have ham : 2 ≤ a*m := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right hz hr.le,
    mul_le_mul_of_nonneg_left hr' (by linarith : 0 ≤ m)]

theorem target_ratio (m : ℝ) (hm : 2 ≤ m) :
    (m^2+1/2)/(4*m^2-1/2) ≤ 1/2 := by
  have h : 0 < 4*m^2-1/2 := by nlinarith
  rw [div_le_iff₀ h]
  nlinarith

theorem column_rank_shift (j : ℕ) (hj : 1 ≤ j) :
    (j+j-1)+2 = 2*j+1 := by omega

theorem column_tail (c C a b t u : ℝ)
    (hc : c*t ≤ a) (hb : b ≤ C*u) (hsmall : C*u ≤ c*t/2) :
    c*t/2 ≤ a-b := by linarith

theorem absorption_threshold (b : ℝ) (hb : b < 1/5) :
    0 < (1-5*b)/6 := by linarith

theorem response_power (r : ℝ) (hr : r ≠ 0) :
    (r^3)^(-2 : ℤ) * r = (r^5)⁻¹ := by
  norm_num
  field_simp

theorem square_column (a b c d : ℝ) :
    (a^2+b^2)*(c^2+d^2) - (a*c+b*d)^2 = (a*d-b*c)^2 := by ring

theorem trace_tail_power (h : ℝ) (hh : h ≠ 0) :
    h^3*(h^8)⁻¹ = (h^5)⁻¹ := by
  field_simp

theorem tensor_difference {A : Type*} [Ring A] (x y p q : A) :
    x*y-x*p*y*q = x*(1-p)*y+x*p*y*(1-q) := by
  noncomm_ring

theorem spin_constant (a : ℝ) :
    (1/3)*(a/4)^3 = a^3/192 := by ring

theorem angular_cubic (m : ℝ) :
    (m+1)*(m+2)*(m+3)/3 = m^3/3+2*m^2+11*m/3+2 := by ring

end SpectralResponse
#print axioms SpectralResponse.angular_step
#print axioms SpectralResponse.angular_even
#print axioms SpectralResponse.angular_odd
#print axioms SpectralResponse.cumulative_count
#print axioms SpectralResponse.degree_index
#print axioms SpectralResponse.normalization_step
#print axioms SpectralResponse.energy_gap
#print axioms SpectralResponse.taylor_moment
#print axioms SpectralResponse.channel_exponent
#print axioms SpectralResponse.interpolation_scale
#print axioms SpectralResponse.radial_barrier
#print axioms SpectralResponse.target_ratio
#print axioms SpectralResponse.column_rank_shift
#print axioms SpectralResponse.column_tail
#print axioms SpectralResponse.absorption_threshold
#print axioms SpectralResponse.response_power
#print axioms SpectralResponse.square_column
#print axioms SpectralResponse.trace_tail_power
#print axioms SpectralResponse.tensor_difference
#print axioms SpectralResponse.spin_constant
#print axioms SpectralResponse.angular_cubic

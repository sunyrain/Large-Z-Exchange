import Mathlib.Data.Real.Basic
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite identities from Edge-Profile.tex. The variational limit,
continuous measures and many-body inputs are outside this supplement. -/
namespace EdgeProfile

open Finset

theorem pair_exponent (j : ℕ) :
    2*(j+1)*j = 2*j*(j-1)+4*j := by
  cases j with
  | zero => simp
  | succ k =>
    rw [Nat.succ_sub_one]
    ring

theorem node_rescale (l n k : ℝ) (hl : l ≠ 0) (hn : n ≠ 0) (hk : k ≠ 0) :
    2*(-1/(2*n^2)- -1/(2*k^2)) = ((l/k)^2-(l/n)^2)/l^2 := by
  field_simp
  ring

theorem radial_exponent (l j : ℕ) :
    2*l+3+2*j+2*j = 2*(l+2*j)+3 := by ring

theorem coefficient_cancel (a b c d : ℝ) (hb : b ≠ 0) (hc : c ≠ 0) :
    (a/(b*c))*(b*c*d) = a*d := by field_simp

theorem norm_ratio (p q a u v : ℝ)
    (hp : p ≠ 0) (hq : q ≠ 0) (ha : a ≠ 0) :
    ((p*u)*(q*v)*a)/(p*q*a) = u*v := by field_simp

theorem degree_cost (l j x y : ℝ) :
    -l*x-(l+2*j)*y-(2*j+1)*x =
    -(l+2*j)*x-(l+2*j)*y-x := by ring

theorem secant_lower (x y z p q : ℝ)
    (hp : 0 < p) (hq : 0 < q) (h : (z-y)/q ≤ (y-x)/p) :
    (z-y)/q ≤ (z-x)/(p+q) := by
  have ha := (div_le_div_iff₀ hq hp).mp h
  apply (div_le_div_iff₀ hq (by linarith : 0 < p+q)).mpr
  nlinarith

theorem total_cap (r : ℝ) (hr : 0 < r) :
    1/(2*r^2)+(1-r)/(2*r^3)=1/(2*r^3) := by
  field_simp
  ring

theorem cap_integral_split (x y : ℝ) (hy : y ≠ 0) :
    (y-x)/y = 1-x/y := by field_simp

theorem branch_gap (p a r : ℝ) :
    ((p-a)/r-1)/2-(a/r-1)/2 = (p/2-a)/r := by ring

theorem cancellation_factor (r t u : ℝ) (hr : r ≠ 0) :
    2/r*(t^2/4)*(2*r/u) = t^2/u := by field_simp; ring

theorem monotone_window (x y t : ℝ)
    (h : 0 ≤ t) (hy : y ≤ x) : t*y ≤ t*x := by
  exact mul_le_mul_of_nonneg_left hy h

theorem saturated_test (u a b c : ℝ)
    (hu : a ≤ u) (h : b ≤ c) : (u-a)*(b-c) ≤ 0 := by
  exact mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hu) (sub_nonpos.mpr h)

theorem empty_test (u a b : ℝ)
    (hu : u ≤ a) (h : 0 ≤ b) : (u-a)*b ≤ 0 := by
  exact mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr hu) h

theorem quadratic_split {A : Type*} [Ring A] (x y k : A) :
    (x+y)*k*(x+y)-x*k*x = x*k*y+y*k*x+y*k*y := by noncomm_ring

theorem positive_kernel (x y z : ℝ) :
    x+y-2*z = (x-z)+(y-z) := by ring

theorem energy_maximal (u v x y : ℝ)
    (h : v-u=x+y) (hx : x ≤ 0) (hy : y ≤ 0) : v ≤ u := by linarith

theorem derivative_error (r e h c : ℝ) (hh : 0 < h)
    (he : |r-e*h| ≤ c*h^2) : |r/h-e| ≤ c*h := by
  rw [show r/h-e=(r-e*h)/h by field_simp, abs_div, abs_of_pos hh]
  apply (div_le_iff₀ hh).mpr
  nlinarith

theorem mass_conversion (a : ℝ) (ha : a ≠ 0) :
    2*((1-a)/(2*a))+1 = 1/a := by field_simp; ring

theorem channel_mean (l : ℝ) :
    l+1+2/3+1/2 = l+13/6 := by ring

theorem final_coefficient (l p i : ℝ) :
    l+13/6+(-1/2+(3/2+p+i))/3 = l+5/2+(p+i)/3 := by ring

theorem angular_weight (n : ℕ) :
    (∑ j ∈ range n, (2*j+1)) = n^2 := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [sum_range_succ, ih]
    ring

theorem layer_multiplier (d u b : ℝ) :
    d*(u+b)^3/6-d*u^3/6 = d*b*u^2/2+d*b^2*u/2+d*b^3/6 := by ring

theorem layer_location (h b t : ℝ) :
    h-t < 2*b ↔ h-2*b < t := by constructor <;> intro a <;> linarith

theorem cutoff_rank : (4/3 : ℝ)*(3/4)=1 := by norm_num

theorem numerator_sign (r t q : ℝ) (hr : 0 < r) (ht : q < t) :
    r*q < r*t := mul_lt_mul_of_pos_left ht hr

theorem arctangent_identity :
    ((120/119 : ℝ)-1/239)/(1+(120/119)*(1/239)) = 1 := by norm_num

end EdgeProfile
#print axioms EdgeProfile.pair_exponent
#print axioms EdgeProfile.node_rescale
#print axioms EdgeProfile.radial_exponent
#print axioms EdgeProfile.coefficient_cancel
#print axioms EdgeProfile.norm_ratio
#print axioms EdgeProfile.degree_cost
#print axioms EdgeProfile.secant_lower
#print axioms EdgeProfile.total_cap
#print axioms EdgeProfile.cap_integral_split
#print axioms EdgeProfile.branch_gap
#print axioms EdgeProfile.cancellation_factor
#print axioms EdgeProfile.monotone_window
#print axioms EdgeProfile.saturated_test
#print axioms EdgeProfile.empty_test
#print axioms EdgeProfile.quadratic_split
#print axioms EdgeProfile.positive_kernel
#print axioms EdgeProfile.energy_maximal
#print axioms EdgeProfile.derivative_error
#print axioms EdgeProfile.mass_conversion
#print axioms EdgeProfile.channel_mean
#print axioms EdgeProfile.final_coefficient
#print axioms EdgeProfile.angular_weight
#print axioms EdgeProfile.layer_multiplier
#print axioms EdgeProfile.layer_location
#print axioms EdgeProfile.cutoff_rank
#print axioms EdgeProfile.numerator_sign
#print axioms EdgeProfile.arctangent_identity

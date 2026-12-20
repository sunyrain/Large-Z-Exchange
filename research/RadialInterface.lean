import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Scalar identities and scale inequalities in Radial-Interface.tex.
These checks do not assert the spectral or PDE estimates. -/
namespace RadialInterface

theorem paired_rows (d h v : ℝ) (hh : 0 < h) (hv : 0 < v) :
    (d/(h*v))*(d*v/h^3)=(d/h^2)^2 := by
  field_simp

theorem local_kinetic (e v g u : ℝ)
    (hd : e ≤ v) (hu : 0 ≤ u) (hh : g ≤ e) :
    e*u+g*u ≤ 2*v*u := by nlinarith

theorem scaling_velocity (a e b : ℝ) (ha : 0 < a) :
    (e/a^2)*(b/a)=(e*b)/a^3 := by
  field_simp

theorem scaling_values (d e a v : ℝ) (ha : 0 < a)
    (he : 0 < e) (hv : 0 < v) :
    (d/a^2)/((e/a^2)*(v/a))=a*(d/(e*v)) ∧
    (d/a^2)*(v/a)/(e/a^2)=(d*v/e)/a := by
  constructor <;> field_simp

theorem energy_derivative (w v e u p q g : ℝ)
    (h : -e^2*q+w*u=g) :
    2*e^2*p*q-v*u^2-2*w*u*p = -v*u^2-2*p*g := by
  rw [← h]
  ring

theorem first_derivative_cancellation (p b : ℝ) (hp : 0 < p) :
    2*(-b/(2*p))*p+b=0 := by
  field_simp
  ring

theorem liouville_coefficient (p b c : ℝ) (hp : 0 < p) :
    (3*b^2/(4*p^2)-c/(2*p))/p^2
       = 3*b^2/(4*p^4)-c/(2*p^3) := by
  field_simp

theorem oscillator_identity (e u v a r : ℝ)
    (h : -e^2*a-u=r) : 2*u*v+2*e^2*v*a= -2*v*r := by
  rw [← h]
  ring

theorem source_length (d e : ℝ) (hd : 0 < d) (he : 0 < e) :
    (d/e)^2*(e/d)=d/e := by field_simp

theorem turn_kinetic (s e : ℝ) (hs : 0 < s) (h : e^2=s^3) :
    e^2/s^2=s := by
  rw [h]
  field_simp

theorem turn_transition (s d e : ℝ) (hs : 0 < s) (h : e^2=s^3) :
    e^2/s^2 * (s*(d/s^2))=d := by
  rw [h]
  field_simp

theorem outer_product (a b c d : ℝ) :
    (a*b+c*d)^2 ≤ 2*(a*b)^2+2*(c*d)^2 := by
  nlinarith [sq_nonneg (a*b-c*d)]

theorem angular_difference (l : ℝ) :
    (l+1)*(l+2)-l*(l+1)=2*l+2 ∧
    2*l+1 ≤ (l+1)*(l+2)-l*(l+1) := by
  constructor
  · ring
  · linarith

theorem angular_weight (l : ℝ) :
    (l+1)^2-l^2=2*l+1 := by ring

theorem wronskian (x y p q : ℝ) :
    p*y+x*q-(x*q+y*p)=0 := by ring

theorem spectral_division (a b z t : ℝ) (h : a-b ≠ 0)
    (k : a*z-z*b=t) : z=t/(a-b) := by
  rw [eq_div_iff h, ← k]
  ring

theorem narrow_balance (s : ℝ) (hs : 0 < s) :
    s+s^2/s=2*s := by
  field_simp
  ring

theorem band_hs (e d p : ℝ) (he : 0 ≤ e) (hp : 0 < p) (hd : 0 ≤ d) :
    (min d p)^2*(e/p) ≤ d*e := by
  rw [← mul_div_assoc, div_le_iff₀ hp]
  rcases le_total d p with h | h
  · rw [min_eq_left h]
    nlinarith [mul_le_mul_of_nonneg_left h (mul_nonneg hd he)]
  · rw [min_eq_right h]
    nlinarith [mul_le_mul_of_nonneg_left h (mul_nonneg hp.le he)]

theorem threshold_power (b k t : ℝ) :
    -3/2 + 3*(1-t)/2 + ((-1+b)-(1+k))/2 = -1+(b-k-3*t)/2 := by ring

theorem separated_power (b t : ℝ) :
    -1+(1-t)/2+(-1+b)/2= -1+(b-t)/2 := by ring

theorem threshold_saving (b k t : ℝ) (hb : 0 < b)
    (hk : k < b/8) (ht : t < b/8) :
    b/4 < (b-k-3*t)/2 ∧ b/4 < b/2-t := by
  constructor <;> linarith

theorem same_sign_ratio (b : ℝ) :
    b-(3*b)/4=b/4 := by ring

end RadialInterface
#print axioms RadialInterface.paired_rows
#print axioms RadialInterface.local_kinetic
#print axioms RadialInterface.scaling_velocity
#print axioms RadialInterface.scaling_values
#print axioms RadialInterface.energy_derivative
#print axioms RadialInterface.first_derivative_cancellation
#print axioms RadialInterface.liouville_coefficient
#print axioms RadialInterface.oscillator_identity
#print axioms RadialInterface.source_length
#print axioms RadialInterface.turn_kinetic
#print axioms RadialInterface.turn_transition
#print axioms RadialInterface.outer_product
#print axioms RadialInterface.angular_difference
#print axioms RadialInterface.angular_weight
#print axioms RadialInterface.wronskian
#print axioms RadialInterface.spectral_division
#print axioms RadialInterface.narrow_balance
#print axioms RadialInterface.band_hs
#print axioms RadialInterface.threshold_power
#print axioms RadialInterface.separated_power
#print axioms RadialInterface.threshold_saving
#print axioms RadialInterface.same_sign_ratio

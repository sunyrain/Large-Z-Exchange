import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-! Identities for Inside-Pressure.tex.
No analytic spectral or regularity statement is assumed as an axiom. -/
namespace InsidePressure

theorem window_product {R : Type*} [Ring R] (a b f x : R)
    (hc : x*f=f*x) :
    x*(a*f*b)-(a*f*b)*x=(x*a-a*x)*f*b+a*f*(x*b-b*x) := by
  have h : a*x*f*b=a*f*x*b := by rw [mul_assoc a x f, hc, ← mul_assoc a f x]
  calc
    _ = (x*a-a*x)*f*b+a*f*(x*b-b*x)+(a*x*f*b-a*f*x*b) := by noncomm_ring
    _ = _ := by rw [h, sub_self, add_zero]

theorem localization_split {R : Type*} [Ring R] (b x y : R) :
    b-(x*b*x+y*b*y)=(1-x^2-y^2)*b+x*(x*b-b*x)+y*(y*b-b*y) := by
  noncomm_ring

theorem differentiated_localization {R : Type*} [Ring R] (p b x : R) :
    p*(b-x*b*x)=p*b-x*(p*b)*x-(p*x-x*p)*b*x := by
  noncomm_ring

theorem reference_swap {R : Type*} [Ring R] (x q b u : R) :
    x*b*x*(q+u)-(q+u)*x*b*x-x*(b*q-q*b)*x=
    x*b*x*u-u*x*b*x+x*b*(x*q-q*x)-(q*x-x*q)*b*x := by
  noncomm_ring

theorem radial_sum (v w a : ℝ) (hv : 0 < v) (hw : 0 < w)
    (ha : a ≤ v+w) : a/(v*w) ≤ 1/v+1/w := by
  field_simp
  linarith

theorem coefficient_change (x y a b c u : ℝ) :
    (u-a)*x+(u-b)*y=(u-c)*(x+y)-((a-c)*x+(b-c)*y) := by ring

theorem pressure_gradient (x y a b c w : ℝ) :
    (a-c)*x+(b-c)*y=(a-w)*x+(b-w)*y+(w-c)*(x+y) := by ring

theorem local_gradient (x y a b c w : ℝ) (h : x+y=0) :
    (a-c)*x+(b-c)*y=(a-w)*x+(b-w)*y := by
  rw [pressure_gradient x y a b c w, h, mul_zero, add_zero]

theorem separation_inverse (x y z : ℝ) (h : x ≠ y) :
    (x-y)*(z/(x-y))=z := by
  have ht : x-y ≠ 0 := sub_ne_zero.mpr h
  field_simp

theorem opposite_sign_distance (x y : ℝ) (hx : 0 ≤ x) (hy : y ≤ 0) :
    x-y=x+(-y) ∧ x ≤ x-y ∧ -y ≤ x-y := by
  constructor
  · ring
  · constructor <;> linarith

theorem energy_pairing (a b c d : ℝ) :
    (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by ring

theorem mixed_derivatives (x y z : ℝ) :
    (x+y)-(z+y)=x-z := by ring

theorem uneven_slice (d e : ℝ) :
    (-1/2+d/2-e)+(3*e/4+d/4)-d= -1/2-d/2+(d-e)/4 := by ring

theorem energy_interpolation (d : ℝ) :
    ((-1/2-d/2)+(-1/2+d/2))/2= -1/2 := by ring

theorem row_balance (e : ℝ) :
    (-1/2-e/2)+(-3/2+e/2)= -2 := by ring

theorem pressure_cost (s : ℝ) :
    (-2)+(1+2*s)= -1+2*s ∧ -3+(2+4*s)= -1+4*s := by
  constructor <;> ring

theorem divergence_cost (d s : ℝ) :
    1-d+2*(-3/2+d/2)+(1+s)= -1+s := by ring

end InsidePressure
#print axioms InsidePressure.window_product
#print axioms InsidePressure.localization_split
#print axioms InsidePressure.differentiated_localization
#print axioms InsidePressure.reference_swap
#print axioms InsidePressure.radial_sum
#print axioms InsidePressure.coefficient_change
#print axioms InsidePressure.pressure_gradient
#print axioms InsidePressure.local_gradient
#print axioms InsidePressure.separation_inverse
#print axioms InsidePressure.opposite_sign_distance
#print axioms InsidePressure.energy_pairing
#print axioms InsidePressure.mixed_derivatives
#print axioms InsidePressure.uneven_slice
#print axioms InsidePressure.energy_interpolation
#print axioms InsidePressure.row_balance
#print axioms InsidePressure.pressure_cost
#print axioms InsidePressure.divergence_cost

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-! Finite algebra in Scalar-Interface.tex. -/
namespace ScalarInterface

theorem upper_energy (k t u : ℝ) :
    ((k+t*u)^2-k^2)/2=t*u*(k+t*u/2) := by ring

theorem lower_energy (k t u : ℝ) :
    ((k-t*(1-u))^2-k^2)/2= -t*(1-u)*(k-t*(1-u)/2) := by ring

theorem upper_reflection (k t u : ℝ) :
    k+(-t)*(1-u)=k-t*(1-u) := by ring

theorem lower_reflection (k t u : ℝ) :
    k-(-t)*(1-(1-u))=k+t*u := by ring

theorem triangle_jacobian (p q : ℝ) :
    (p+q)^2-(p-q)^2=4*p*q := by ring

theorem crossing_difference (p q k : ℝ) :
    (p^2-k^2)/2-(q^2-k^2)/2=(p-q)*(p+q)/2 := by ring

theorem log_coefficient (p q k : ℝ) (h : p+q ≠ 0) :
    q*((p^2-k^2)/2)/(p+q)+p*((q^2-k^2)/2)/(p+q)=(p*q-k^2)/2 := by
  field_simp
  ring

theorem small_log (k t u : ℝ) :
    ((k+t*u)*(k-t*(1-u))-k^2)/2 =
      k*t*(2*u-1)/2-t^2*u*(1-u)/2 := by ring

theorem taylor_plus (k t u v : ℝ) :
    (k-t*v)*(t*u*(k+t*u/2))-(k*t*u/2-t^2*u*v/4)*(2*k+t*(u-v)) =
    -(t^3*u*v*(u+v))/4 := by ring

theorem taylor_minus (k t u v : ℝ) :
    (k+t*u)*(-t*v*(k-t*v/2))-(-k*t*v/2-t^2*u*v/4)*(2*k+t*(u-v)) =
    t^3*u*v*(u+v)/4 := by ring

theorem log_average : (-1/4+1/9 : ℝ)= -5/36 := by norm_num

theorem smooth_average : (-(-5/36)/2-(2/3)/4 : ℝ)= -7/72 := by norm_num

theorem integrated_constant : ((-7/72)/3+1/108 : ℝ)=(-5/6)/36 := by norm_num

theorem matched_tail (x : ℝ) : (-x+x/2)/2 = -x/4 := by ring

theorem jump_sign (x : ℝ) : -(-x/4)/2-(-x/4)/2=x/4 := by ring

theorem frozen_ratio (x y : ℝ) (hy : y ≠ 0) : x/y*y = x := by field_simp

theorem tail_subtraction (k : ℝ) (hk : k ≠ 0) :
    1/k-k/(1+k^2)=1/(k*(1+k^2)) := by
  have hh : 0 < 1+k^2 := by linarith [sq_nonneg k]
  field_simp
  ring

theorem coordinate_gain (h t : ℝ) (hh : 0 ≤ h) (ht : 0 ≤ t) :
    h*t/(1+t) ≤ h := by
  have h1 : 0 < 1+t := by linarith
  rw [div_le_iff₀ h1]
  linarith

end ScalarInterface
#print axioms ScalarInterface.upper_energy
#print axioms ScalarInterface.lower_energy
#print axioms ScalarInterface.upper_reflection
#print axioms ScalarInterface.lower_reflection
#print axioms ScalarInterface.triangle_jacobian
#print axioms ScalarInterface.crossing_difference
#print axioms ScalarInterface.log_coefficient
#print axioms ScalarInterface.small_log
#print axioms ScalarInterface.taylor_plus
#print axioms ScalarInterface.taylor_minus
#print axioms ScalarInterface.log_average
#print axioms ScalarInterface.smooth_average
#print axioms ScalarInterface.integrated_constant
#print axioms ScalarInterface.matched_tail
#print axioms ScalarInterface.jump_sign
#print axioms ScalarInterface.frozen_ratio
#print axioms ScalarInterface.tail_subtraction
#print axioms ScalarInterface.coordinate_gain

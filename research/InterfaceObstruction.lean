import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/-! Scalar reductions for the trial states of Interface-Obstruction.tex.
The density matching estimates and spectral calculus are analytic. -/
namespace InterfaceObstruction

theorem opposite_phases (a b : ℝ) : a*b+a*(-b)=0 := by ring

theorem spin_diagonal (c s x z : ℝ) (h : c^2+s^2=1) :
    (c^2*x+s^2*x+2*c*s*z)+(c^2*x+s^2*x-2*c*s*z)=2*x := by
  linear_combination 2*x*h

theorem kinetic_cost (c s a b : ℝ) (h : c^2+s^2=1) :
    c^2*a+s^2*b-a=s^2*(b-a) := by
  linear_combination a*h

theorem two_channel_cost (k : ℝ) :
    ((5*k/4)^2-(k/4)^2+(7*k/4)^2-(3*k/4)^2)/2=2*k^2 := by ring

theorem relative_tail (q b c t : ℝ) (hb : b ≤ t*q) (hc : 0 ≤ c) :
    q+b-c ≤ (1+t)*q := by linarith

theorem mixed_density (q p e : ℝ) (he : 0 < e) :
    (1-e)*p+e*((q-(1-e)*p)/e)=q := by
  field_simp
  ring

theorem mixed_lower (q p e : ℝ) (he : 0 < e)
    (hp : (1-e)*p ≤ (1-e/2)*q) :
    q/2 ≤ (q-(1-e)*p)/e := by
  rw [le_div_iff₀ he]
  linarith

theorem mixed_positive (a b e : ℝ) (ha : 0 < a) (hb : 0 ≤ b)
    (he : 0 < e) (hf : e < 1) : 0 < (1-e)*a+e*b := by
  exact add_pos_of_pos_of_nonneg (mul_pos (sub_pos.mpr hf) ha)
    (mul_nonneg he.le hb)

theorem determinant_mean (u v t : ℝ) :
    ((u+t*v)^2-(u-t*v)^2)/2=2*t*u*v := by ring

theorem corrected_expectation (a b c e : ℝ) :
    (1-e)*a+e*c-((1-e)*b+e*c)=(1-e)*(a-b) := by ring

theorem logarithmic_coefficients :
    ((1-(1/4)^2)/(2*(1/4)) : ℝ)=15/8 ∧
    ((1-(5/4)^2)/(2*(5/4)) : ℝ)= -9/40 ∧
    ((1-(3/4)^2)/(2*(3/4)) : ℝ)=7/24 ∧
    ((1-(7/4)^2)/(2*(7/4)) : ℝ)= -33/56 := by norm_num

theorem sign_test (a b c d : ℝ) (ha : 1/2 < a) (hb : b < 9/4)
    (hc : c < 2) (hd : 1 < d) :
    2/5 < 15*a/8-9*b/40-7*c/24+33*d/56 := by linarith

theorem projected_rank_one (t : ℝ) (ht : t ≠ 1) :
    (1-t)*(1+t/(1-t))=1 := by
  have hz : 1-t ≠ 0 := sub_ne_zero.mpr (Ne.symm ht)
  field_simp
  ring

theorem channel_count :
    (2*((1:ℝ)/16-1))= -15/8 := by norm_num

theorem cost_scale :
    ((-15:ℝ)/8+2*(9/16))= -3/4 := by norm_num

theorem trace_scale :
    ((1:ℝ)-15/8+9/16+1/128)= -39/128 := by norm_num

theorem layer_powers :
    (1-4*(3/128):ℝ) > 1/128 ∧
    ((-1:ℝ)/128+3/128)>1/128 ∧
    (15/16-2/128:ℝ)>0 := by norm_num

theorem angular_powers :
    (1-2*(3/128):ℝ)>1/128 ∧
    (1/16-3/128:ℝ)>1/128 := by norm_num

theorem correction_powers :
    ((100:ℝ)-9)> -3/4 ∧
    ((100:ℝ)-9/2+9/16-15/16)> -39/128-1 := by norm_num

end InterfaceObstruction
#print axioms InterfaceObstruction.opposite_phases
#print axioms InterfaceObstruction.spin_diagonal
#print axioms InterfaceObstruction.kinetic_cost
#print axioms InterfaceObstruction.two_channel_cost
#print axioms InterfaceObstruction.relative_tail
#print axioms InterfaceObstruction.mixed_density
#print axioms InterfaceObstruction.mixed_lower
#print axioms InterfaceObstruction.mixed_positive
#print axioms InterfaceObstruction.determinant_mean
#print axioms InterfaceObstruction.corrected_expectation
#print axioms InterfaceObstruction.logarithmic_coefficients
#print axioms InterfaceObstruction.sign_test
#print axioms InterfaceObstruction.projected_rank_one
#print axioms InterfaceObstruction.channel_count
#print axioms InterfaceObstruction.cost_scale
#print axioms InterfaceObstruction.trace_scale
#print axioms InterfaceObstruction.layer_powers
#print axioms InterfaceObstruction.angular_powers
#print axioms InterfaceObstruction.correction_powers

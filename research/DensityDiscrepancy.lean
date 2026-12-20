import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Algebraic checks accompanying Density-Discrepancy.tex.
The analytic propagation, density and spectral estimates are inputs. -/
namespace DensityDiscrepancy

theorem separated_profiles (u v : ℝ) (h : u = 0 ∨ v = 0) :
    (u+v)^2 - (u-v)^2 = 0 := by
  rcases h with hu | hv
  · rw [hu]; ring
  · rw [hv]; ring

theorem dropped_profile (u v : ℝ) :
    v-u*v=(1-u)*v := by ring

theorem nuclear_shell (p b : ℝ) :
    1-b/2-2*(p-1)=3-2*p-b/2 := by ring

theorem threshold_gain (p b : ℝ) (hp : 3/2 ≤ p) (hb : 0 < b) :
    3-2*p-b/2 < 0 := by linarith

theorem subcritical_gain (p b : ℝ) (hb : 0 < b)
    (hp : b < 6 - 4*p) :
    0 < 3-2*p-b/2 ∧ -2*p < 6-6*p := by
  constructor <;> linarith

theorem outer_shell (p b : ℝ) :
    -2+b-5*(p-1)=3-5*p+b := by ring

theorem critical_power (p b : ℝ) (hp : 3/2 ≤ p) (hb : 0 < b) :
    0 < 6*p-6-2*p+b := by linarith

theorem outer_absorption (a t k : ℝ) (ha : 0 ≤ a)
    (hk : 2 ≤ k) (h : k*a ≤ a+t) : a ≤ t := by nlinarith

theorem spin_weight (x : ℝ) (hx : 0 < x) :
    2*x^2*(1/x^2)=2 := by
  field_simp

theorem trap_endpoint (d y z : ℝ) (h : d = y+(1:ℝ)/2-z) :
    2*y-2*z = -1+2*d := by linarith

theorem physical_sign (u v z d : ℝ) (h : u-v = -z+d) :
    -z*u-(-z*v)=z^2-z*d := by
  rw [show u = v-z+d by linarith]
  ring

theorem core_powers :
    (1/12-5/512 : ℝ) > 1/16 ∧
    (1/128-9/(8*1024)-1/(2*1024) : ℝ) > 0 := by norm_num

theorem pauli_scalar (g q : ℝ) :
    (g-q)^2+g*(1-g)=q*(1-g)*q+(1-q)*g*(1-q) := by
  ring

theorem mass_tail (a b x y e d : ℝ)
    (h : (a+x)-(b+y) ≤ e) (k : b-a ≤ d) :
    x+y ≤ e+d+2*y := by linarith

theorem weight_inner (r s : ℝ) :
    2-r + (3*r/2 - 3/2 - r/4 + (-1+s)/2 - s/4)
       = r/4 + s/4 := by ring

theorem weight_outer (r s : ℝ) :
    2-r + (3*r/2 - 3/2 - r + (-1+s)/2 - s/4)
       = -r/2 + s/4 := by ring

theorem exterior_choice (r s : ℝ) (hr : -(1/3) ≤ r) (hs : 0 < s) :
    0 < 1+s+3*r := by linarith

theorem critical_interpolation :
    (1/6 + 5/6*(3/5) : ℝ) = 2/3 ∧
    (5/8*(3/5)+3/8*(1/3) : ℝ) = 1/2 ∧
    (5/8*(3/5)+3/8 : ℝ) = 3/4 := by norm_num

theorem high_power (s : ℝ) :
    2+(-3:ℝ)/6+(-2-1+s)/2=s/2 ∧
    3+(-2-1+s)*(3/4)=3/4+3*s/4 := by
  constructor <;> ring

theorem low_exterior :
    ((-3:ℝ)+3/2*(4*(2/3))) = 1 ∧
    (2+1/3-3*(2/3):ℝ) = 1/3 ∧
    (3+1/2-3/2:ℝ) = 2 := by norm_num

theorem localized_mass (r s : ℝ) (hr : r ≤ 0) (hs : 0 < s) :
    0 < r/2-s/8+(s/2-5*r/4)/2 := by linarith

theorem nuclear_upper (a b r : ℝ) (ha : 0 ≤ a)
    (hr : r ≤ 1/4) (h : a ≤ b+2*r*a) : a ≤ 2*b := by nlinarith

theorem classical_cusp_power (p : ℝ) (hp : 2 < p) :
    0 < 3-6/p := by
  rw [sub_pos, div_lt_iff₀ (by linarith : 0 < p)]
  linarith

theorem probe_powers (s : ℝ) (hs : 1 ≤ s) (ht : s < 5/2) :
    3/2 ≤ 3/(3-s) ∧ 3/(3-s) < 6 := by
  have hd : 0 < 3-s := by linarith
  rw [le_div_iff₀ hd, div_lt_iff₀ hd]
  constructor <;> linarith

theorem field_powers (s : ℝ) (hs : 3/2 < s) (ht : s < 3) :
    2 < 3/(3-s) := by
  rw [lt_div_iff₀ (by linarith : 0 < 3-s)]
  linarith

end DensityDiscrepancy
#print axioms DensityDiscrepancy.separated_profiles
#print axioms DensityDiscrepancy.dropped_profile
#print axioms DensityDiscrepancy.nuclear_shell
#print axioms DensityDiscrepancy.threshold_gain
#print axioms DensityDiscrepancy.subcritical_gain
#print axioms DensityDiscrepancy.outer_shell
#print axioms DensityDiscrepancy.critical_power
#print axioms DensityDiscrepancy.outer_absorption
#print axioms DensityDiscrepancy.spin_weight
#print axioms DensityDiscrepancy.trap_endpoint
#print axioms DensityDiscrepancy.physical_sign
#print axioms DensityDiscrepancy.core_powers
#print axioms DensityDiscrepancy.pauli_scalar
#print axioms DensityDiscrepancy.mass_tail
#print axioms DensityDiscrepancy.weight_inner
#print axioms DensityDiscrepancy.weight_outer
#print axioms DensityDiscrepancy.exterior_choice
#print axioms DensityDiscrepancy.critical_interpolation
#print axioms DensityDiscrepancy.high_power
#print axioms DensityDiscrepancy.low_exterior
#print axioms DensityDiscrepancy.localized_mass
#print axioms DensityDiscrepancy.nuclear_upper
#print axioms DensityDiscrepancy.classical_cusp_power
#print axioms DensityDiscrepancy.probe_powers
#print axioms DensityDiscrepancy.field_powers

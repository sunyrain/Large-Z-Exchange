import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-! Finite algebra for Jump-Pressure.tex. -/
namespace JumpPressure

theorem transverse_clip (x y K k : ℝ) (hK : K ≠ 0) :
    4*K^2 * (k^2-2*y-((x+y)/K-K/2)^2) =
      4*K^2*(k^2-2*y)-(2*(x+y)-K^2)^2 := by
  field_simp
  ring

theorem gap_product (x y p q k : ℝ) (hp : p^2=k^2+2*x)
    (hq : q^2=k^2-2*y) :
    (p-q)*(p+q)=2*(x+y) := by nlinarith

theorem transverse_factor (K p q : ℝ) :
    4*K^2*q^2-(p^2-q^2-K^2)^2 =
      ((p+q)^2-K^2)*(K^2-(p-q)^2) := by ring

theorem lower_speed (k p q : ℝ) (hp : p ≠ 0) (hq : q ≠ 0) :
    k/p-k/q = -(p-q)*k/(p*q) := by field_simp; ring

theorem upper_speed (k p q : ℝ) (hp : p ≠ 0) (hq : q ≠ 0) :
    k/p+k/q = (p+q)*k/(p*q) := by field_simp; ring

theorem clipped_quadratic (K p q : ℝ) (hp : 0 ≤ p-q)
    (hl : p-q ≤ K) (hu : K ≤ p+q) :
    0 ≤ 4*K^2*q^2-(p^2-q^2-K^2)^2 := by
  have hk : 0 ≤ K := le_trans hp hl
  rw [transverse_factor]
  exact mul_nonneg (sub_nonneg.mpr (pow_le_pow_left₀ hk hu 2))
    (sub_nonneg.mpr (pow_le_pow_left₀ hp hl 2))

theorem ball_ordering (p q : ℝ) (hq : 0 ≤ q) : p-q ≤ p+q := by linarith

theorem sym_average (a b p q : ℝ) :
    (a+b)/2*(p-q) = (a*(p-q)+b*(p-q))/2 := by ring

theorem strip_integrand (a D : ℝ) (hd : 0 < D) (ha : a ≤ D) :
    a/D^2 ≤ 1/D := by
  field_simp
  exact ha

theorem high_velocity (u v w : ℝ) (hu : 0 < u) (hv : 0 < v)
    (hw : w ≤ u+v) :
    w/(u*v) ≤ 1/u+1/v := by
  field_simp
  linarith

theorem cost_window (κ τ : ℝ) (hk : κ ≤ τ/4) (ht : 0 ≤ τ) :
    -1+τ/2 ≤ (1-κ)+(-1+τ)-3/2+(1-κ)/2 := by linarith

theorem pressure_cut (κ σ : ℝ) (hk : κ ≤ σ) :
    -1+σ ≤ -3+(1+2*σ)+(1-κ) := by linarith

theorem narrow_slice (κ σ : ℝ) (hk : κ ≤ σ) (hs : 0 ≤ σ) :
    -1+σ ≤ (-1+15*σ/2)-1+(1-κ) := by linarith

theorem high_column_exponents :
    (-2+1/2 : ℝ)= -3/2 ∧ (-2+3/2 : ℝ)= -1/2 ∧
    (-2+5/2-2 : ℝ)= -3/2 := by norm_num

theorem interpolation_exponent :
    ((-3/2 + 1/2)/2 : ℝ) = -1/2 := by norm_num

theorem high_products :
    (-4+5/2 : ℝ) = -3/2 ∧ (-2+5/2 : ℝ)=1/2 := by norm_num

theorem endpoint_derivative (a b u v : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    v/b-u/a = (v*a-u*b)/(a*b) := by field_simp

end JumpPressure
#print axioms JumpPressure.transverse_clip
#print axioms JumpPressure.gap_product
#print axioms JumpPressure.transverse_factor
#print axioms JumpPressure.lower_speed
#print axioms JumpPressure.upper_speed
#print axioms JumpPressure.clipped_quadratic
#print axioms JumpPressure.ball_ordering
#print axioms JumpPressure.sym_average
#print axioms JumpPressure.strip_integrand
#print axioms JumpPressure.high_velocity
#print axioms JumpPressure.cost_window
#print axioms JumpPressure.pressure_cut
#print axioms JumpPressure.narrow_slice
#print axioms JumpPressure.high_column_exponents
#print axioms JumpPressure.interpolation_exponent
#print axioms JumpPressure.high_products
#print axioms JumpPressure.endpoint_derivative

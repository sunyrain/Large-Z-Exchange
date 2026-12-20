import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-! Scalar steps accompanying Geometry-Response.tex. -/
namespace GeometryResponse

theorem normal_slope (r q ρ : ℝ) (hr : r ≠ 0) (hs : ρ ≠ 0) :
    (r^2 - q^2 + ρ^2)/(2*r*ρ) - (r-q)/ρ = (ρ^2-(r-q)^2)/(2*r*ρ) := by
  field_simp
  ring

theorem slope_bound (r q ρ : ℝ) (hr : 0 < r) (hs : 0 < ρ)
    (hc : (r-q)^2 ≤ ρ^2) :
    0 ≤ (ρ^2-(r-q)^2)/(2*r*ρ) ∧ (ρ^2-(r-q)^2)/(2*r*ρ) ≤ ρ/(2*r) := by
  have h1 : 0 < 2*r := mul_pos (by norm_num) hr
  constructor
  · exact div_nonneg (sub_nonneg.mpr hc) (mul_pos h1 hs).le
  · rw [div_le_div_iff₀ (mul_pos h1 hs) h1]
    nlinarith [mul_nonneg (sq_nonneg (r-q)) hr.le]

theorem area_weight (r q ρ : ℝ) (hr : r ≠ 0) (hq : q ≠ 0) :
    q^2 * (ρ / (r*q)) = (q/r)*ρ := by
  field_simp

theorem taylor_slope (k b c ρ : ℝ) :
    ρ*(k+ρ*b)-ρ*(k+ρ*c) = ρ^2*(b-c) := by ring

theorem shell_determinant (k : ℝ) (hk : k ≠ 0) :
    (-1/k^2)^2 * (-(k^2)) = -1/k^2 := by field_simp

theorem scale_conversion (s u h ρ : ℝ) (hu : u ≠ 0)
    (hh : h ≠ 0) (hr : ρ ≠ 0) (heq : s=h*u) :
    s/u = ρ/(ρ/h) := by
  rw [heq]
  field_simp

theorem phase_gap (a b d : ℝ)
    (ha : -d ≤ a ∧ a ≤ d) (hb : -d ≤ b ∧ b ≤ d) :
    -(2*d) ≤ a-b ∧ a-b ≤ 2*d := by constructor <;> linarith

theorem aligned_derivatives (k l a b : ℝ)
    (ha : k ≤ a) (hb : k ≤ b) (hl : 0 ≤ l) (hu : l ≤ 1) :
    k ≤ (1-l)*a+l*b := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr ha),
    mul_nonneg hl (sub_nonneg.mpr hb)]

theorem endpoint_decay (d T : ℝ) (hd : 0 < d) (ht : 0 ≤ T) :
    T/(1+d*T)^3 ≤ 1/d/(1+d*T)^2 := by
  have h : 0 < 1+d*T := by linarith [mul_nonneg hd.le ht]
  field_simp
  linarith

theorem narrow_cost (d e : ℝ) (hd : 0 < d) (he : e ≤ d) :
    d*e/d/d ≤ 1 := by
  field_simp
  exact he

theorem layer_scale (h d e : ℝ) (hh : h ≠ 0) (hd : d ≠ 0) :
    d*e/h^3*(h/d)/d = e/d/h^2 := by field_simp

theorem step_scale (h d e : ℝ) (hh : h ≠ 0) (hd : d ≠ 0) :
    d*e/h^3*(h/d)*(1/d) = e/d/h^2 := by field_simp

theorem high_scale (h e M : ℝ) (hh : h ≠ 0) (hm : M ≠ 0) :
    M^3*e/h^3*(h*M)/M^3/M^2 = e/M/h^2 := by field_simp

theorem normal_transfer (p K V : ℝ) :
    ((p+K)^2/2+V)-(p^2/2+V)=K*(p+K/2) := by ring

theorem negative_step (K : ℝ) (hk : K ≠ 0) : -K*(1/K) = -1 := by field_simp

end GeometryResponse
#print axioms GeometryResponse.normal_slope
#print axioms GeometryResponse.slope_bound
#print axioms GeometryResponse.area_weight
#print axioms GeometryResponse.taylor_slope
#print axioms GeometryResponse.shell_determinant
#print axioms GeometryResponse.scale_conversion
#print axioms GeometryResponse.phase_gap
#print axioms GeometryResponse.aligned_derivatives
#print axioms GeometryResponse.endpoint_decay
#print axioms GeometryResponse.narrow_cost
#print axioms GeometryResponse.layer_scale
#print axioms GeometryResponse.step_scale
#print axioms GeometryResponse.high_scale
#print axioms GeometryResponse.normal_transfer
#print axioms GeometryResponse.negative_step

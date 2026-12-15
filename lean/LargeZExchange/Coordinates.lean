import LargeZExchange.Boundary
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-! Pointwise identities for the Kepler change of coordinates in B3 §3.
The radial collision and the singular inverse chart are excluded explicitly. -/

noncomputable section
namespace LargeZExchange.Kepler
open Set

def time (u m : ℝ) := 2*u*(1 + m*u + u^2/3)
def distance (u m : ℝ) := 2*u*Real.sqrt (1 + m*u + u^2/4)
def angle (u w : ℝ) := u*(w^2 - 1)/4 - 1/u
def denom (w z : ℝ) := 1 + w^2 + 2*w*z
def radius (w z : ℝ) := 2 / Real.sqrt (denom w z)

theorem time_deriv (u m : ℝ) :
    HasDerivAt (fun t => time t m) (2*(1 + 2*m*u + u^2)) u := by
  have h := hasDerivAt_id' u
  convert (h.const_mul 2).mul (((h.const_mul m).const_add 1).add
    ((h.pow 2).div_const 3)) using 1
  simp only [Pi.add_apply, Pi.pow_apply]
  ring

theorem angle_deriv (u w : ℝ) : HasDerivAt (angle u) (u*w/2) w := by
  convert (((((hasDerivAt_id' w).pow 2).sub_const 1).const_mul u).div_const 4).sub_const
    (1/u) using 1
  ring

theorem radius_deriv {w z : ℝ} (h : 0 < denom w z) :
    HasDerivAt (radius w) (-w*(radius w z)^3/4) z := by
  have hd : HasDerivAt (denom w) (2*w) z := by
    convert ((hasDerivAt_id' z).const_mul (2*w)).const_add (1+w^2) using 1
    ring
  have hs := Real.sqrt_ne_zero'.mpr h
  convert (hasDerivAt_const z (2:ℝ)).div (hd.sqrt h.ne') hs using 1
  unfold radius
  field_simp
  ring

theorem radius_relation {w z : ℝ} (h : 0 < denom w z) :
    (radius w z)^2 * denom w z = 4 := by
  unfold radius
  rw [div_pow, Real.sq_sqrt h.le]
  field_simp
  norm_num

theorem distance_eq {u w : ℝ} (hu : 0 < u) (hw : 0 < w) :
    distance u (angle u w) = w*u^2 := by
  have h : 1 + angle u w*u + u^2/4 = (u*w/2)^2 := by
    unfold angle
    field_simp
    ring
  rw [distance, h, Real.sqrt_sq (by positivity)]
  ring

theorem angle_iff {u w z : ℝ} (hu : 0 < u) (hw : 0 < w)
    (hr : u^2 * denom w z = 4) : |angle u w| ≤ 1 ↔ |z| ≤ 1 := by
  have he : angle u w = -u*(1 + w*z)/2 := by
    unfold angle
    unfold denom at hr
    field_simp
    linarith
  have hg : 1 - (angle u w)^2 = (u^2*w^2/4) * (1 - z^2) := by
    rw [he]
    unfold denom at hr
    linarith
  rw [← sq_le_one_iff_abs_le_one, ← sq_le_one_iff_abs_le_one,
    ← sub_nonneg, hg, mul_nonneg_iff_of_pos_left (by positivity), sub_nonneg]

theorem distance_cutoff {e w z : ℝ} (he : 0 < e) (he' : e ≤ 2/3) (hw : 0 < w)
    (hz : z ∈ Icc (-1 : ℝ) 1) (hd : 0 < denom w z) :
    e < distance (radius w z) (angle (radius w z) w) ↔
    lower (4/e) z < w ∧ w < upper (4/e) z := by
  have hu : 0 < radius w z := by unfold radius; positivity
  have hW : 6 ≤ 4/e := (le_div_iff₀ he).mpr (by linarith)
  rw [distance_eq hu hw, ← inside_iff hW hz hw, ← mul_lt_mul_iff_left₀ hd,
    mul_assoc, radius_relation hd]
  have h : (w + 1/w + 2*z)*w = denom w z := by
    unfold denom
    field_simp
    ring
  rw [← h, lt_sub_iff_add_lt, lt_div_iff₀ he]
  conv_rhs => rw [← mul_lt_mul_iff_left₀ hw]
  constructor <;> intro hlt <;> linarith

/-- The product of dt/du, the two absolute Jacobian factors and 1/(2 t² D).
This is a density identity. A substitution theorem for the original double
integral is a separate analytic step. -/
theorem jacobian {w z : ℝ} (hw : 0 < w) (hd : 0 < denom w z) :
    let u := radius w z
    let m := angle u w
    (1/2 : ℝ) * deriv (fun t => time t m) u / (time u m ^ 2 * distance u m) *
        |deriv (angle u) w| * |deriv (radius w) z| = kernel w z := by
  let u := radius w z
  have hu : 0 < u := by unfold u radius; positivity
  have hr : u^2 * (1 + w^2 + 2*w*z) = 4 := radius_relation hd
  have ht : time u (angle u w) = u^3*(1+3*w^2)/6 := by
    unfold time angle
    field_simp
    ring
  have ht' : 2*(1 + 2*angle u w*u + u^2) = u^2*(1+w^2-2*w*z)/2 := by
    unfold angle
    field_simp
    linarith
  change (1/2 : ℝ) * deriv (fun t => time t (angle u w)) u /
    (time u (angle u w) ^ 2 * distance u (angle u w)) *
    |deriv (angle u) w| * |deriv (radius w) z| = _
  rw [(time_deriv _ _).deriv, (angle_deriv _ _).deriv, (radius_deriv hd).deriv, ht, ht',
    distance_eq hu hw, abs_of_pos (by positivity : 0 < u*w/2)]
  have hab : |-w*(radius w z)^3/4| = w*u^3/4 := by
    change |-w*u^3/4| = _
    rw [neg_mul, neg_div, abs_neg, abs_of_pos (by positivity)]
  rw [hab]
  unfold kernel
  field_simp
  linear_combination -288 * (1 + w^2 - 2*w*z) * hr

end LargeZExchange.Kepler

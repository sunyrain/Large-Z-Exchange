import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FunProp

/-!
Section B3.1 of the large-Z exchange manuscript. The starting point is the
two-variable kernel after flattening the angular boundary. The primitive
separates the leading quadratic term from a slowly varying remainder.
-/

noncomputable section
namespace LargeZExchange.Kepler

open Set MeasureTheory
open scoped Interval

def kernel (w z : ℝ) : ℝ :=
  9 * w * ((1 + w^2)^2 - 4*w^2*z^2) / (32 * (1 + 3*w^2)^2)

def remainder (w z : ℝ) : ℝ :=
  ((1 - 3*z^2) * Real.log (1 + 3*w^2) +
    (1 + 3*z^2) * (1 - 1 / (1 + 3*w^2))) / 48

def primitive (w z : ℝ) : ℝ := w^2 / 64 + remainder w z

theorem kernel_continuous (z : ℝ) : Continuous (fun w => kernel w z) := by
  unfold kernel
  exact Continuous.div (by fun_prop) (by fun_prop) (by intro w; positivity)

theorem primitive_continuous {f : ℝ → ℝ} (hf : Continuous f) :
    Continuous (fun z => primitive (f z) z) := by
  unfold primitive remainder
  fun_prop (disch := intros; positivity)

theorem remainder_deriv (w z : ℝ) :
    HasDerivAt (fun t => remainder t z) (kernel w z - w / 32) w := by
  have h : HasDerivAt (fun t : ℝ => 1 + 3*t^2) (6*w) w := by
    convert (((hasDerivAt_id' w).pow 2).const_mul 3).const_add 1 using 1
    ring
  have hp : 1 + 3*w^2 ≠ 0 := by positivity
  have h₁ := (h.log hp).const_mul (1 - 3*z^2)
  have h₂ := (((hasDerivAt_const w (1:ℝ)).div h hp).const_sub 1).const_mul (1 + 3*z^2)
  unfold remainder
  convert (h₁.add h₂).div_const 48 using 1
  unfold kernel
  field_simp
  ring

theorem primitive_deriv (w z : ℝ) :
    HasDerivAt (fun t => primitive t z) (kernel w z) w := by
  unfold primitive
  convert (((hasDerivAt_id' w).pow 2).div_const 64).add (remainder_deriv w z) using 1
  ring

theorem integral_kernel (a b z : ℝ) :
    (∫ w in a..b, kernel w z) = primitive b z - primitive a z :=
  intervalIntegral.integral_eq_sub_of_hasDerivAt (fun w _ => primitive_deriv w z)
    ((kernel_continuous z).intervalIntegrable _ _)

theorem integral_remainder (a b z : ℝ) :
    (∫ w in a..b, kernel w z - w/32) = remainder b z - remainder a z :=
  intervalIntegral.integral_eq_sub_of_hasDerivAt (fun w _ => remainder_deriv w z)
    (((kernel_continuous z).sub (continuous_id.div_const 32)).intervalIntegrable _ _)

/-- One estimate works both at the small root and near the moving upper endpoint. -/
theorem kernel_error {w z : ℝ} (hw : 0 ≤ w) (hz : z ∈ Icc (-1 : ℝ) 1) :
    |kernel w z - w/32| ≤ w / (1 + 3*w^2) := by
  have hsq : z^2 ≤ 1 := by nlinarith [hz.1, hz.2]
  have h₀ := mul_nonneg (pow_nonneg hw 3) (sq_nonneg z)
  have h₁ := mul_nonneg (pow_nonneg hw 3) (sub_nonneg.mpr hsq)
  unfold kernel
  rw [abs_le]
  constructor <;> field_simp <;> nlinarith [pow_nonneg hw 3]

theorem remainder_small {a z : ℝ} (ha : 0 ≤ a) (hz : z ∈ Icc (-1 : ℝ) 1) :
    |remainder a z| ≤ a^2 := by
  have h : ‖∫ w in (0:ℝ)..a, kernel w z - w/32‖ ≤ a * |a - 0| := by
    apply intervalIntegral.norm_integral_le_of_norm_le_const
    intro w hw
    rw [uIoc_of_le ha] at hw
    rw [Real.norm_eq_abs]
    refine (kernel_error hw.1.le hz).trans ?_
    exact (div_le_self hw.1.le (by nlinarith [sq_nonneg w])).trans hw.2
  rw [integral_remainder, Real.norm_eq_abs, sub_zero, abs_of_nonneg ha] at h
  have hr : remainder 0 z = 0 := by simp [remainder]
  rwa [hr, sub_zero, ← sq] at h

theorem remainder_large {W b z : ℝ} (hW : 6 ≤ W) (hb : W - 3 ≤ b)
    (hb' : b ≤ W + 3) (hz : z ∈ Icc (-1 : ℝ) 1) :
    |remainder b z - remainder W z| ≤ 3 / W := by
  have hwpos : 0 < W := by linarith
  have h : ‖∫ w in W..b, kernel w z - w/32‖ ≤ (1/W) * |b-W| := by
    apply intervalIntegral.norm_integral_le_of_norm_le_const
    intro w hw
    have hl : W ≤ 2*w := by
      rcases mem_uIoc.mp hw with ⟨h₁, h₂⟩ | ⟨h₁, h₂⟩ <;> linarith
    have hwp : 0 ≤ w := by linarith
    rw [Real.norm_eq_abs]
    refine (kernel_error hwp hz).trans ?_
    rw [div_le_div_iff₀ (by positivity) hwpos]
    nlinarith [mul_le_mul_of_nonneg_left hl hwp]
  rw [integral_remainder, Real.norm_eq_abs] at h
  have hdist : |b-W| ≤ 3 := abs_le.mpr ⟨by linarith, by linarith⟩
  exact h.trans ((mul_le_mul_of_nonneg_left hdist (by positivity : 0 ≤ 1/W)).trans_eq
    (by ring))

end LargeZExchange.Kepler

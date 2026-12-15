import LargeZExchange.FinitePart
import Mathlib.MeasureTheory.Integral.DominatedConvergence

/-! B3 §3.1. Averaging the sharp finite part over a family of cutoff radii. -/

noncomputable section
namespace LargeZExchange.Kepler
open Set Filter MeasureTheory
open scoped Topology

theorem band_continuous : Continuous band := by
  have h : Continuous (Function.uncurry slice) := by
    have eq : Function.uncurry slice = fun p : ℝ × ℝ =>
        primitive (upper p.1 p.2) p.2 - primitive (lower p.1 p.2) p.2 := by
      funext p
      exact integral_kernel _ _ _
    rw [eq]
    unfold primitive remainder upper lower
    fun_prop (disch := intros; positivity)
  exact intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' h (-1) 1

/-- The scale d represents δ/r. The weight is typically minus the derivative
of the smooth cutoff. -/
def averaged (weight : ℝ → ℝ) (d : ℝ) := ∫ a in (1:ℝ)..2, weight a * sharp (a*d)

theorem averaged_error {weight : ℝ → ℝ} (hc : Continuous weight)
    (hn : ∀ a ∈ Icc (1:ℝ) 2, 0 ≤ weight a) (hm : (∫ a in (1:ℝ)..2, weight a) = 1)
    {d : ℝ} (hd : 0 < d) (hd' : d ≤ 1/3) :
    |averaged weight d - 1/16| ≤ 13*d/2 := by
  have hab : (1 : ℝ) ≤ 2 := by norm_num
  have ha : ∀ a ∈ Icc (1:ℝ) 2, a*d ≠ 0 := by
    intro a h
    have : 0 < a := by linarith [h.1]
    positivity
  have hs : ContinuousOn (fun a => sharp (a*d)) (Icc (1:ℝ) 2) := by
    unfold sharp
    have h₁ : ContinuousOn (fun a : ℝ => 4 / (a*d)) (Icc (1:ℝ) 2) :=
      continuousOn_const.div (by fun_prop) ha
    apply (band_continuous.comp_continuousOn h₁).sub
    exact continuousOn_const.div (by fun_prop)
      (fun a h => mul_ne_zero (by norm_num) (pow_ne_zero 2 (ha a h)))
  have hi : IntervalIntegrable (fun a => weight a * sharp (a*d)) volume 1 2 :=
    (hc.continuousOn.mul hs).intervalIntegrable_of_Icc hab
  have hw := hc.intervalIntegrable 1 2 (μ := volume)
  have hb : ‖∫ a in (1:ℝ)..2, weight a * sharp (a*d) - weight a * (1/16)‖ ≤
      ∫ a in (1:ℝ)..2, weight a * (13*d/2) := by
    apply intervalIntegral.norm_integral_le_of_norm_le hab _ (hw.mul_const _)
    apply Eventually.of_forall
    intro a h
    have h₀ : 0 < a := by linarith [h.1]
    have h₁ := hn a ⟨h.1.le, h.2⟩
    have had : a*d ≤ 2*d := mul_le_mul_of_nonneg_right h.2 hd.le
    rw [Real.norm_eq_abs, ← mul_sub, abs_mul, abs_of_nonneg h₁]
    apply mul_le_mul_of_nonneg_left _ h₁
    apply (sharp_error (mul_pos h₀ hd) (by linarith)).trans
    linarith
  rw [intervalIntegral.integral_sub hi (hw.mul_const _), intervalIntegral.integral_mul_const,
    intervalIntegral.integral_mul_const, hm, one_mul, one_mul, Real.norm_eq_abs] at hb
  exact hb

/-- Every continuous, nonnegative, normalized weight on [1,2] has the same limit. -/
theorem averaged_limit {weight : ℝ → ℝ} (hc : Continuous weight)
    (hn : ∀ a ∈ Icc (1:ℝ) 2, 0 ≤ weight a) (hm : (∫ a in (1:ℝ)..2, weight a) = 1) :
    Tendsto (averaged weight) (𝓝[>] 0) (𝓝 (1/16)) := by
  rw [tendsto_iff_norm_sub_tendsto_zero]
  have ht : Tendsto (fun d : ℝ => 13*d/2) (𝓝[>] 0) (𝓝 0) := by
    have h : Continuous (fun d : ℝ => 13*d/2) := by fun_prop
    simpa using h.continuousWithinAt (s := Ioi 0) (x := 0) |>.tendsto
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) _ ht
  filter_upwards [self_mem_nhdsWithin,
    mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (by norm_num : (0:ℝ) < 1/3))] with d hd hd'
  rw [Real.norm_eq_abs]
  exact averaged_error hc hn hm hd (le_of_lt hd')

end LargeZExchange.Kepler

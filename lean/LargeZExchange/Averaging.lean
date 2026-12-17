import LargeZExchange.Angular

/-! The uniform average on one cell at fixed mean count. This file
starts with the relative variance formula, without the spectral limit. -/

namespace LargeZExchange.Angular
noncomputable section
open MeasureTheory Set

def rounding (x : ℝ) := Int.fract x * (1-Int.fract x)
def penalty (l : ℝ) := -192 * average (fun x => rounding (l*x/16))

theorem first_cell {x : ℝ} (h : |x| ≤ 1) : rounding x = |x| - x^2 := by
  obtain ⟨hl,hu⟩ := abs_le.mp h
  unfold rounding
  rcases lt_or_ge x 0 with hn | hp
  · rw [abs_of_neg hn]
    have hf : ⌊x⌋ = -1 := Int.floor_eq_iff.mpr (by norm_num; exact ⟨hl,hn⟩)
    unfold Int.fract
    rw [hf]
    push_cast
    ring
  rw [abs_of_nonneg hp]
  rcases hu.eq_or_lt with rfl | ht
  · norm_num
  rw [Int.fract_eq_self.mpr ⟨hp,ht⟩]
  ring

theorem scaled_cell {l x : ℝ} (hl : 0 ≤ l) (hu : l ≤ 16) (hx : |x| ≤ 1) :
    rounding (l*x/16) = l/16 * |x| - (l/16)^2 * x^2 := by
  have he : |l*x/16| = l/16*|x| := by
    rw [abs_div,abs_mul,abs_of_nonneg hl, abs_of_nonneg (by norm_num : 0 ≤ (16:ℝ))]
    ring
  rw [first_cell, he]
  · ring
  rw [he]
  nlinarith [mul_nonneg hl (sub_nonneg.mpr hx)]

theorem averaged {l : ℝ} (hl : 0 ≤ l) (hu : l ≤ 16) :
    average (fun x => rounding (l*x/16)) =
      l/16*average abs - (l/16)^2*average (fun x => x^2) := by
  have hc : Continuous weight := by unfold weight; fun_prop
  have ha := hc.mul (angular_continuous continuous_abs)
  have hb := hc.mul (angular_continuous (f := fun x => x^2) (by fun_prop))
  unfold average
  rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul,
      ← intervalIntegral.integral_sub ((ha.intervalIntegrable _ _).const_mul _)
        ((hb.intervalIntegrable _ _).const_mul _)]
  apply intervalIntegral.integral_congr
  intro s hs
  rw [uIcc_of_le (by norm_num)] at hs
  have hd : Continuous (displacement s) := by unfold displacement; fun_prop
  have e : (∫ z in (0:ℝ)..1, rounding (l * displacement s z / 16)) =
      ∫ z in (0:ℝ)..1, l/16 * |displacement s z| - (l/16)^2*(displacement s z)^2 := by
    apply intervalIntegral.integral_congr
    intro z hz
    rw [uIcc_of_le (by norm_num)] at hz
    exact scaled_cell hl hu (in_range hs hz)
  dsimp only
  rw [e,intervalIntegral.integral_sub ((hd.abs.intervalIntegrable _ _).const_mul _)
    (((hd.pow 2).intervalIntegrable _ _).const_mul _),
    intervalIntegral.integral_const_mul,intervalIntegral.integral_const_mul]
  ring

theorem parabola {l : ℝ} (hl : 0 ≤ l) (hu : l ≤ 16) :
    penalty l = -12*average abs*l + (197/700)*l^2 := by
  rw [penalty,averaged hl hu,squared]
  ring

theorem negative_bound : 36 + penalty 12 ≤ -18627363/30940000 := by
  rw [parabola (by norm_num) (by norm_num)]
  linarith [absolute_lower]

theorem negative : 36 + penalty 12 < -3/5 := by
  linarith [negative_bound]

end
end LargeZExchange.Angular
